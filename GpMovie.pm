# GpMovie: renders the frames of a movie in parallel, using one Gnuplot
# session per worker.
#
# A movie script loads it with
#
#   use FindBin;
#   use lib "$FindBin::Bin/../utils-gp";
#   use GpMovie;
#
# and then calls GpMovie::render with two callbacks: one that lists the input
# files of a frame, and one that returns the Gnuplot commands that draw it. See
# the documentation of each function below.
package GpMovie;
use strict;
use warnings;
use File::Path qw(remove_tree);
use IO::Select;
use IPC::Open3;
use Symbol qw(gensym);
use Time::HiRes qw(stat time sleep);

# Returns the number of physical cores, or 4 if it can't be found
sub physical_cores {
    my $uname=`uname`;
    if($uname=~/Linux/) {

        # Count the distinct (core, socket, node) triples
        my %c;
        for(`lscpu -p`) {
            next if /^#/;
            my @f=split /,/;
            $c{"$f[1],$f[2],$f[3]"}=1;
        }
        return scalar keys %c if %c;
    } elsif($uname=~/Darwin/) {
        my $n=`sysctl -n hw.physicalcpu_max`;
        chomp $n;
        return $n if $n;
    }
    return 4;
}

# Makes the directory for the frames of an output directory, so that
# "sim.odr" gets "sim.frames". Returns the base name ("sim") and the frames
# directory.
sub frames_dir {
    my $e=shift;
    my $ebase=$e;
    $ebase=~s/\.odr\/?$// or die "Filename should end in '.odr'\n";
    my $odir="$ebase.frames";
    mkdir $odir unless -e $odir;
    return ($ebase,$odir);
}

# Reads a Gnuplot header. A line can start with a three-letter tag such as
# "UND:"; it is kept, without the tag, if the tag is set in %on, and is
# dropped otherwise.
#   $file   the header file.
#   %on     the tags to keep, e.g. (UND=>$opt_u,TRA=>$opt_t).
sub read_header {
    my ($file,%on)=@_;
    open my $fh,'<',$file or die "Can't open Gnuplot header $file\n";
    my $s="";
    while(<$fh>) {
        if(/^([A-Z]{3}):/) {
            next unless $on{$1};
            s/^[A-Z]{3}://;
        }
        $s.=$_;
    }
    close $fh;
    return $s;
}

# Waits up to $secs seconds for a file to appear. Returns true if it exists.
sub wait_for_file {
    my ($f,$secs)=@_;
    my $t0=time;
    sleep 0.5 until -e $f || time-$t0>$secs;
    return -e $f;
}

# Turns a shell command into a Gnuplot command that runs it
sub gp_system {
    my $c=shift;
    $c=~s/([\\"])/\\$1/g;
    return "system \"$c\"\n";
}

# Renders frames in parallel. Frames are handed out one at a time, each to
# the next worker that is free, so that faster workers render more of them.
# Frames that the simulation writes while this runs are picked up too.
#
# A frame is rendered once it is complete: when the next frame's main file
# exists, or when the frame's files have not changed for "settle" seconds.
# Rendering stops at the first frame whose main file is missing, or is older
# than the previous frame's (so it is left over from an earlier run). With
# "follow", it waits for such frames instead.
#
# Options:
#   files    => sub {my $k=shift; ...} returns the input files of frame $k.
#               The first is its main file, which says whether the frame
#               exists.
#   gnuplot  => sub {my ($k,$w)=@_; ...} returns the Gnuplot commands for
#               frame $k, run by worker $w (numbered from 1; use it to name
#               temporary files). Each worker is one Gnuplot session; a reset
#               is sent before each frame. The commands must write the image
#               and finish with "set output".
#   prepare  => sub {my ($k,$w)=@_; ...} optional: returns a shell command that
#               the worker runs before the Gnuplot commands, e.g. to write
#               temporary files that they read.
#   command  => sub {my ($k,$w)=@_; ...} instead of gnuplot: returns a shell
#               command that renders frame $k. Each frame is a new process.
#   workers  => the number of workers (default: the physical cores).
#   first    => the first frame (default 0).
#   step     => the spacing between frames (default 1).
#   last     => the last frame to render (default: no limit).
#   follow   => if set, wait up to this many seconds for each new frame.
#   settle   => seconds without changes after which a frame whose next frame
#               doesn't exist yet counts as complete (default 2).
#
# Prints a line as each frame is finished, and returns the number of frames
# rendered.
sub render {
    my %o=@_;
    my $files=$o{files} or die "GpMovie::render needs 'files'\n";
    my $gnuplot=$o{gnuplot};
    my $command=$o{command};
    die "GpMovie::render needs one of 'gnuplot' and 'command'\n"
        unless defined $gnuplot xor defined $command;
    my $prepare=$o{prepare};
    my $nw=$o{workers}||physical_cores();
    my $step=$o{step}||1;
    my $last=$o{last};
    my $follow=$o{follow};
    my $settle=defined $o{settle}?$o{settle}:2;
    my $mtime=sub {return (stat $_[0])[9];};

    my $sel=IO::Select->new;
    my (%wk,%retried,@retry,$t_prev,$noted_wait);
    my $k=$o{first}||0;
    my $more=1;
    my $n_done=0;
    my $t_start=time;
    my $t_new=time;
    local $|=1;

    # Checks whether frame $k can be rendered. Returns "ready", "writing" (it
    # may not be complete yet), "missing" or "stale", and for "missing" the
    # file that is missing.
    my $status=sub {
        my $k=shift;
        my @f=$files->($k);
        return ("missing",$f[0]) unless -e $f[0];
        my $t=$mtime->($f[0]);
        return "stale" if defined $t_prev && $t<$t_prev;
        my ($g)=$files->($k+$step);
        return "ready" if -e $g && $mtime->($g)>=$t;
        my ($newest,$absent)=($t,undef);
        for(@f[1..$#f]) {
            if(-e) {
                my $u=$mtime->($_);
                $newest=$u if $u>$newest;
            } else {
                $absent=$_ unless defined $absent;
            }
        }
        return "writing" if time-$newest<$settle;
        return defined $absent?("missing",$absent):"ready";
    };

    # Returns the lowest worker number not in use
    my $free_id=sub {
        my %used=map {$$_{id}=>1} values %wk;
        my $i=1;
        $i++ while $used{$i};
        return $i;
    };

    # Starts a process whose standard error comes back here, and whose
    # standard output goes to this script's
    my $start=sub {
        my ($id,@cmd)=@_;
        my $err=gensym;
        my $pid=open3(my $in,'>&STDOUT',$err,@cmd);
        $in->autoflush(1);
        my $w={id=>$id,pid=>$pid,in=>$in,err=>$err,buf=>"",frame=>undef};
        $wk{$err}=$w;
        $sel->add($err);
        return $w;
    };

    # Removes a worker whose process has finished. If a Gnuplot worker exits
    # while rendering a frame, that frame is tried once more.
    my $end=sub {
        my $w=shift;
        $sel->remove($w->{err});
        delete $wk{$w->{err}};
        close $w->{in} if $w->{in};
        close $w->{err};
        waitpid $w->{pid},0;
        my $f=$w->{frame};
        return unless defined $f;
        if($command) {
            if($?) {print STDERR "Frame $f failed (worker $$w{id})\n";}
            else {print "Frame $f (worker $$w{id})\n";$n_done++;}
        } else {
            print STDERR "Gnuplot exited while rendering frame $f (worker $$w{id})",
                $retried{$f}++?"\n":"; trying again\n";
            push @retry,$f if $retried{$f}==1;
        }
    };

    # Sends frame $k to worker $w, or to a new worker if $w is undefined
    my $send=sub {
        my ($w,$k)=@_;
        if($command) {
            my $id=$free_id->();
            $w=$start->($id,'/bin/sh','-c',$command->($k,$id));
            $w->{frame}=$k;
            close $w->{in};$w->{in}=undef;
            return;
        }
        $w=$start->($free_id->(),'gnuplot','-d') unless $w;
        $w->{frame}=$k;$w->{noted}=0;
        my $s="reset\n";
        $s.=gp_system($prepare->($k,$w->{id})) if $prepare;
        $s.=$gnuplot->($k,$w->{id})."\nset output\nprint \"__frame_done__ $k\"\n";
        local $SIG{PIPE}='IGNORE';
        $end->($w) unless print {$w->{in}} $s;
    };

    # Handles a line of a worker's standard error. For Gnuplot, the marker
    # line means that the frame is finished; anything else is passed on,
    # headed by the frame it came from.
    my $line=sub {
        my ($w,$l)=@_;
        if($gnuplot && $l=~/^__frame_done__ (\d+)$/) {
            print "Frame $1 (worker $$w{id})\n";
            $w->{frame}=undef;$n_done++;
        } else {
            my $f=defined $w->{frame}?$w->{frame}:"?";
            print STDERR "Output for frame $f (worker $$w{id}):\n" unless $w->{noted};
            $w->{noted}=1;
            print STDERR "$l\n";
        }
    };

    while(1) {

        # Give frames to idle workers, starting new workers as needed
        while(1) {
            my ($w)=grep {!defined $$_{frame}} values %wk;
            last unless $w || keys %wk<$nw;
            if(@retry) {$send->($w,shift @retry);next;}
            last unless $more;
            if(defined $last && $k>$last) {$more=0;last;}
            my ($st,$file)=$status->($k);
            if($st eq "ready") {
                $send->($w,$k);
                $t_prev=$mtime->(($files->($k))[0]);
                $k+=$step;$t_new=time;$noted_wait=0;
            } elsif($st eq "writing" || ($follow && time-$t_new<$follow)) {
                print "Waiting for frame $k\n" if time-$t_new>5 && !$noted_wait++;
                last;
            } else {
                if($st eq "stale") {
                    print "Stopping at frame $k, which is older than frame ",$k-$step,
                          " (left over from an earlier run?)\n";
                } elsif($follow) {
                    print "Stopping: no frame $k after waiting $follow s\n";
                } elsif($file ne ($files->($k))[0]) {
                    print "Stopping at frame $k: $file is missing\n";
                }
                $more=0;
            }
        }
        my $busy=grep {defined $$_{frame}} values %wk;
        last unless $more || $busy || @retry;

        # Wait for output from the workers. If a worker is free and waiting
        # for a frame to be written, check again after a short time.
        my $idle=keys %wk<$nw || $busy<keys %wk;
        my $dt=$more&&$idle?0.25:undef;
        unless($busy) {sleep $dt;next;}
        for my $h ($sel->can_read($dt)) {
            my $w=$wk{$h};
            my $buf;
            if(sysread $h,$buf,65536) {
                $w->{buf}.=$buf;
                $line->($w,$1) while $w->{buf}=~s/^(.*)\n//;
            } else {
                $line->($w,$w->{buf}) if $w->{buf} ne "";
                $end->($w);
            }
        }
    }

    # Close the Gnuplot sessions
    $end->($_) for values %wk;
    printf "Rendered %d frames in %.1f s\n",$n_done,time-$t_start;
    return $n_done;
}

# Makes a movie from the frames fr_0000.png, fr_0001.png, ... with FFmpeg,
# then deletes the frames directory if that worked.
#   $odir   the frames directory.
#   $movie  the movie file to write.
# Options: codec ("h265", the default, or "h264", which more players
# support), framerate (default 30), preset (default "veryslow"), crf (default
# 17), filter (an FFmpeg -vf filter; default none) and keep (if set, don't
# delete the frames). The two codecs' crf scales differ: H.264 needs a crf
# about 5 lower than H.265 for the same quality.
my %codecs=(h265=>['libx265','hvc1'],h264=>['libx264','avc1']);
sub make_movie {
    my ($odir,$movie,%o)=@_;
    my $c=$codecs{$o{codec}||'h265'}
        or die "Unknown codec '$o{codec}'; use h264 or h265\n";
    my @vf=defined $o{filter}?('-vf',$o{filter}):();
    my @cmd=('ffmpeg','-framerate',$o{framerate}||30,'-y','-i',"$odir/fr_%4d.png",
             '-preset',$o{preset}||'veryslow','-c:v',$$c[0],
             '-crf',defined $o{crf}?$o{crf}:17,'-pix_fmt','yuv420p',@vf,
             '-tag:v',$$c[1],'-movflags','faststart',$movie);
    if(system(@cmd)!=0) {
        print STDERR "FFmpeg failed, so the frames in $odir are kept\n";
        return 0;
    }
    remove_tree($odir) unless $o{keep};
    return 1;
}

1;
