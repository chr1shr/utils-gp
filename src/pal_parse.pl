#!/usr/bin/perl
# Generates gp_pal_defs.hh and gp_pal_defs.cc from the palette definitions in
# palettes.txt. See CLAUDE.md for the format of that file.
use strict;
use warnings;

# Checks a palette once all of its colors have been read. It needs at least
# two colors, each component must be a number from 0 to 255, and explicit
# positions must start at 0, end at 1, and never decrease. Repeated positions
# are allowed, giving a sharp change of color.
sub check_palette {
    my ($name,$st)=@_;
    die "Palette '$name' needs at least two colors\n" if @$st<2;
    foreach my $s (@$st) {
        foreach my $v (@$s[0..2]) {
            die "Palette '$name': color component '$v' is not a number from 0 to 255\n"
                unless $v=~/^\d+(\.\d*)?$/&&$v<=255;
        }
    }
    return if @{$st->[0]}==3;

    # Evaluate the positions, which may be written as expressions such as
    # 5/9., after checking that they contain only arithmetic
    my ($first,$prev);
    foreach my $s (@$st) {
        my $e=$s->[3];
        die "Palette '$name': can't read position '$e'\n" unless $e=~m{^[-+*/.0-9eE()]+$};
        my $pos=eval $e;
        die "Palette '$name': can't evaluate position '$e'\n" if $@||!defined $pos;
        die "Palette '$name': position '$e' is less than the one before it\n"
            if defined $prev&&$pos<$prev;
        $first=$pos unless defined $first;
        $prev=$pos;
    }
    die "Palette '$name': positions must start at 0 and end at 1\n"
        if abs($first)>1e-9||abs($prev-1)>1e-9;
}

# Palette data: the color values of all palettes in order, and for each
# palette its long and short names, whether its colors are equally spaced,
# its number of colors, and the offset of its first color in @c
my (@c,@lname,@sname,@equal,@ncol,@offset,%seen);
my $l=0;
open my $in,'<','palettes.txt' or die "Can't open palettes file\n";
while(<$in>) {
    $l++;

    # Skip any blank lines
    next if /^[ \t]*\n$/;

    # Search for a palette header line, checking that neither name has been
    # used before
    die "Can't parse header on line $l\n" unless /# (.*) \[(...)\]/;
    my ($ln,$sn)=($1,$2);
    die "Palette name '$ln' is used twice\n" if $seen{$ln}++;
    die "Palette name '$sn' is used twice\n" if $sn ne $ln&&$seen{$sn}++;
    push @lname,$ln;push @sname,$sn;push @offset,scalar @c;

    # Read the colors up to the next blank line or the end of the file. If the
    # first color has three entries, this palette has equal spacing between
    # colors; if it has four, the fourth is the color's position.
    my @st;
    while(<$in>) {
        $l++;
        last if /^[ \t]*\n$/;
        my @a=split;
        die "Can't parse color on line $l\n" unless @a==3||@a==4;
        die "Inconsistent number of entries on line $l\n" if @st&&@a!=@{$st[0]};
        push @c,@a;push @st,[@a];
    }
    die "Palette '$ln' has no colors\n" unless @st;
    check_palette($ln,\@st);
    push @equal,@{$st[0]}==3;push @ncol,scalar @st;
}
close $in;
my $p=@lname;
my $q=@c;
die "No palettes found\n" unless $p>0;

# Output the C++ header file, declaring the two palette data structures
open my $out,'>','gp_pal_defs.hh' or die "Can't open palette info header file\n";
print $out <<EOF;
#ifndef GP_PAL_DEFS_HH
#define GP_PAL_DEFS_HH

#include <cstdio>

#include "gp_palette.hh"

extern const float gp_pal_cols[$q];
extern gp_palette gp_pals[$p];

int gp_pal_index(const char *str);
void gp_list_palettes(FILE *fp=stdout);

#endif
EOF
close $out;

# Output the C++ implementation file, starting with the palette colors,
# twelve to a line
open $out,'>','gp_pal_defs.cc' or die "Can't open palette info implementation file\n";
print $out "#include \"gp_pal_defs.hh\"\n\nconst float gp_pal_cols[$q]={\n";
for(my $k=0;$k<$q;$k+=12) {
    my $e=$k+11<$q-1?$k+11:$q-1;
    print $out "    ",join(',',@c[$k..$e]),$e==$q-1?"\n":",\n";
}

# Output the palette descriptions
print $out "};\n\ngp_palette gp_pals[$p]={\n";
printf $out '    gp_palette(%s,%d,gp_pal_cols+%d,"%s","%s")%s',
    $equal[$_]?"true":"false",$ncol[$_],$offset[$_],
    $sname[$_],$lname[$_],$_==$p-1?"\n":",\n" foreach (0..$p-1);

# Output the functions for matching and listing palette names
print $out <<EOF;
};

/** Finds the index of the palette matching a given string.
 * \\param[in] the string to match.
 * \\return The palette index; if no palette matches then -1 is returned. */
int gp_pal_index(const char *str) {
    for(int i=0;i<$p;i++)
        if(gp_pals[i].match_short(str)) return i;
    for(int i=0;i<$p;i++)
        if(gp_pals[i].match_long(str)) return i;
    return -1;
}

/** Lists the available palettes.
 * \\param[in] fp the file handle to write to. */
void gp_list_palettes(FILE *fp) {
    for(int i=0;i<$p;i++)
        fprintf(fp,"%d: %s [%s]\\n",i,gp_pals[i].lname,gp_pals[i].sname);
}
EOF
close $out;
