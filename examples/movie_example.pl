#!/usr/bin/perl
# An example of making a movie with GpMovie.pm. First make a sequence of test
# fields in waves.odr, by running this in the utils-gp directory:
#
#   bin/gen_test 200 60
#
# and then run
#
#   examples/movie_example.pl
#
# to render the frames into waves.frames and make the movie waves.mov.
use strict;
use warnings;
use Getopt::Std;
use FindBin;
use lib "$FindBin::Bin/../perl";
use GpMovie;

my %opt;
getopts("chp:w",\%opt) or $opt{h}=1;
if($opt{h}) {
    print "Usage: examples/movie_example.pl [-c] [-p <n>] [-w] [<directory>]\n\n",
          "Options:\n",
          "-c      (Add contours of the waves inside the superellipse)\n",
          "-h      (Print this information)\n",
          "-p <n>  (Render using n workers; the default is the physical cores)\n",
          "-w      (Render PNGs only without making a movie)\n\n",
          "The directory defaults to waves.odr.\n";
    exit 0;
}
my $e=@ARGV?$ARGV[0]:"waves.odr";
my $u="$FindBin::Bin/../bin";

# Make the directory for the frames: waves.frames for waves.odr
my ($ebase,$odir)=GpMovie::frames_dir($e);

# Read the Gnuplot header, keeping the contour lines if -c is given, and make
# the substitutions that are the same for every frame
my $gp=GpMovie::read_header("$FindBin::Bin/movie_example.gnuplot",CTR=>$opt{c});
my $set_pal=`$u/gpp_info gnu hea`;
$gp=~s/SET_PALETTE/$set_pal/;

# Returns the input files of frame $k, the main one first. GpMovie uses them to
# tell when a frame exists and has been completely written.
sub frame_files {
    my $k=shift;
    return ("$e/waves.$k","$e/sellipse.$k");
}

# Returns the Gnuplot commands that draw frame $k. Gnuplot runs make_contour
# itself, reading its output through a pipe.
sub frame_script {
    my $k=shift;
    my $s=$gp;
    my $of=sprintf "%s/fr_%04d",$odir,$k;
    $s=~s/OUTFILE/$of/;
    $s=~s/FRAME/$k/;
    $s=~s/INFILE/$e\/waves.$k/;
    $s=~s/CONTOURS/<$u\/make_contour -b -p $e\/sellipse.$k $e\/waves.$k - r -1.2 0.3 9/;
    $s=~s/BOUNDARY/<$u\/make_contour -b $e\/sellipse.$k -/;
    return $s;
}

# Render the frames in parallel, and then make the movie
GpMovie::render(files=>\&frame_files,gnuplot=>\&frame_script,
                workers=>$opt{p});
GpMovie::make_movie($odir,"$ebase.mov") unless $opt{w};
