#ifndef GP_PAL_DEFS_HH
#define GP_PAL_DEFS_HH

#include <cstdio>

#include "gp_palette.hh"

extern const float gp_pal_cols[541];
extern gp_palette gp_pals[17];

int gp_pal_index(const char *str);
void gp_list_palettes(FILE *fp=stdout);

#endif
