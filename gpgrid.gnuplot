# A grid of panels whose edges line up exactly.
#
# With every margin at zero, "set origin" fixes the lower left corner of the
# plotting window and "set size" fixes its size, so panels can be placed on a
# regular lattice and will align to the point. Work in inches: set W and H to
# the canvas size, ax and ay to the lower left corner of the grid, wx and wy
# to the window size, and sx and sy to the gaps between windows. Then set N
# and M to the column and row, counting from zero at the lower left, and call
# @panel.
#
#     W=6.6; H=4.15
#     ax=0.52; ay=0.42; wx=1.285; wy=1.285; sx=0.08; sy=0.08
#     N=0; M=0; @panel
#     plot ...
#
# ax and ay must leave room for the axis labels and tic labels, which are
# drawn outside the window. Conventionally the y axis is labelled only on
# the N=0 column and the x axis only on the M=0 row.
#
# @panel_at places a window at an arbitrary position, in inches, for things
# that do not sit on the lattice, such as a colour bar: set px, py, pw and
# ph first. To align a bar with the right of a four column grid, put it at
#     px = ax+3*(wx+sx)+wx+xpad,  py = ay,  ph = wy
set macros
panel = "set origin (ax+N*(wx+sx))/W,(ay+M*(wy+sy))/H; set size wx/W,wy/H"
panel_at = "set origin px/W,py/H; set size pw/W,ph/H"
