# Fig. 7 structure panel (v2). Run: cd ../data/linb/structures && pymol -cq ../../../scripts/linb_render.pml
load linb_reactant.pdb, R
load linb_top.pdb, T
load linb_product.pdb, P
bg_color white
set ray_opaque_background, 1
set orthoscopic, 1
set stick_radius, 0.11
set sphere_scale, 0.22
set dash_gap, 0.18
set dash_radius, 0.035
set dash_color, grey40
set label_size, 22
set label_position, (0, -1.0, 3)
set label_color, black
set label_font_id, 7
set antialias, 2
set ray_trace_mode, 1
set ray_trace_gain, 0.08
hide everything
select site, (byres ((T and resn CBT and name CL1+C2+C5) around 3.6)) and not resn WAT+CBT and not name N+C+O+H+HA
select rcs, (resi 108 and name CB+HB2+HB3+CG+OD1+OD2) or (resn CBT and name CL1+C2+H3+H4+C5+H6+H7)
orient T and ((resn CBT and name CL1+C2) or (resi 108 and name OD1+CG))
zoom T and ((resn CBT and name CL1+C2+C5+C8) or (resi 108 and name CB+CG+OD1+OD2)), 4.5
clip slab, 40
view v, store
python
from pymol import cmd
for obj in ("R", "T", "P"):
    cmd.disable("all"); cmd.enable(obj); cmd.hide("everything")
    s = "%s and (site or resn CBT or (resi 108 and not name N+C+O+H+HA))" % obj
    cmd.show("sticks", s + " and not (elem H and not (resn CBT or resi 108))")
    cmd.hide("sticks", s + " and elem H and neighbor elem C and not resn CBT")
    cmd.set("stick_transparency", 0.0); cmd.color("grey70", s + " and elem C"); cmd.color("slate", s + " and elem O"); cmd.color("blue", s + " and elem N"); cmd.color("white", s + " and elem H")
    cmd.color("orange", "%s and resn CBT and elem C" % obj); cmd.color("green", "%s and elem CL" % obj)
    cmd.color("aquamarine", "%s and resi 108 and elem C" % obj); cmd.color("red", "%s and resi 108 and elem O" % obj)
    cmd.show("spheres", "%s and rcs" % obj)
    cmd.distance("d1" + obj, "%s and resn CBT and name CL1" % obj, "%s and resn CBT and name C2" % obj)
    cmd.distance("d2" + obj, "%s and resn CBT and name C2" % obj, "%s and resi 108 and name OD1" % obj)
    cmd.hide("labels", "d1" + obj); cmd.hide("labels", "d2" + obj)
    cmd.disable("d1*"); cmd.disable("d2*"); cmd.enable("d1" + obj); cmd.enable("d2" + obj)
    cmd.set_view(cmd.get_view()) 
    cmd.view("v", "recall")
    if obj == "R":
        cmd.label("%s and resi 108 and name OD2" % obj, '"Asp108"')
        cmd.label("%s and resi 109 and name CZ2" % obj, '"Trp109"')
        cmd.label("%s and resi 38 and name ND2" % obj, '"Asn38"')
        cmd.label("%s and resn CBT and name CL1" % obj, '"Cl"')
    cmd.png("linb_%s.png" % {"R": "reactant", "T": "top", "P": "product"}[obj], width=1200, height=1000, dpi=300, ray=1)
python end
quit
