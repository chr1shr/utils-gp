#!/usr/bin/perl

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

open A,"palettes.txt" or die "Can't open palettes file\n";

$p=0;
@c=();
while(<A>) {
    $l++;

    # Skip any blank lines
    next if /^[ \t]*\n$/;

    # Search for a palette header line
    if(/# (.*) \[(...)\]/) {

        # Store palette header information, checking that neither name has
        # been used before
        $lf[$p]=$1;$sf[$p]=$2;
        die "Palette name '$1' is used twice\n" if $seen{$1}++;
        die "Palette name '$2' is used twice\n" if $2 ne $1&&$seen{$2}++;
        $ke[$p]=$#c+1;$nu[$p]=1;

        # Process the first color. If there are three entries, this palette has
        # equal spacing between colors; if there are four entries this palette
        # has unequal spacing.
        @a=split ' ',<A>;$l++;
        die "Can't parse color on line $l\n" unless $#a==2||$#a==3;
        $n[$p]=$#a;
        push @c,@a;
        @st=([@a]);

        # Search for additional colors
        while(<A>) {
            $l++;
            
            # Check for completion of this palette
            last if /^[ \t]*\n$/;

            # Parse the color, and make sure that the number of entries matches
            # the first color
            @a=split;$nu[$p]++;
            die "Can't parse color on line $l\n" unless $#a==2||$#a==3;
            die "Inconsistent number of entries on line $l\n" unless $#a==$n[$p];
            push @c,@a;
            push @st,[@a];
        }
        check_palette($lf[$p],\@st);
        $p++;
    } else {
        die "Can't parse header on line $l\n";
    }
}
close A;

# Output the C++ header file, declaring the two palette data structures
$q=$#c+1;
open A,">gp_pal_defs.hh" or die "Can't open palette info header file\n";
print A <<EOF;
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
close A;

# Output the C++ implementation file
open A,">gp_pal_defs.cc" or die "Can't open palette info implementation file\n";
print A <<EOF;
#include "gp_pal_defs.hh"

const float gp_pal_cols[$q]={
EOF

# Output the palette colors in a compressed format
$k=0;
while($k<$q-12) {
    print A "    ";
    print A "$c[$_]," foreach $k..($k+10);
    $k+=11;
    print A "$c[$k],\n";
    $k++;
}
print A "    ";
print A "$c[$_]," foreach $k..($q-2);
$k=$q-1;

# Output the palette descriptions
print A "$c[$k]\n};\n\ngp_palette gp_pals[$p]={\n";
printf A '    gp_palette(%s,%d,gp_pal_cols+%d,"%s","%s")%s',
    $n[$_]==2?"true":"false",$nu[$_],$ke[$_],
    $lf[$_],$sf[$_],$_==$p-1?"\n":",\n" foreach (0..$p-1);

# Output the function for matching palette names 
print A <<EOF;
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
        fprintf(fp,"%d: %s [%s]\\n",i,gp_pals[i].sname,gp_pals[i].lname);
}
EOF

close A;
