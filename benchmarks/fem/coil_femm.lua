-- Resistance and inductance of 36 round wires of 0.5 mm that are drawn one by one, around an axis, with FEMM 4.2:
-- femm.exe -lua-script=coil_femm.lua
-- It writes coil.txt: frequency, ohms and uH
handle=openfile("coil.txt","w")
d=0.5; outer=0.5629; rows=12; layers=3; inner=5
for _,f in {1,20000,100000,300000} do
 newdocument(0)
 mi_probdef(f,"millimeters","axi",1e-8,0,25)
 mi_addmaterial("Air",1,1,0) mi_addmaterial("Cu",1,1,0,0,58)
 mi_addcircprop("c",1,1)
 mi_addnode(0,-40) mi_addnode(0,40) mi_addsegment(0,-40,0,40) mi_addarc(0,-40,0,40,180,3)
 mi_addblocklabel(1,20) mi_selectlabel(1,20) mi_setblockprop("Air",1,0,"",0,0,0) mi_clearselected()
 mi_addboundprop("open",0,0,0,0,0,0,1/(4e-7*3.14159265358979*0.04),0,2)
 mi_selectarcsegment(40,0) mi_setarcsegmentprop(3,"open",0,0) mi_clearselected()
 skin=503.3*sqrt(1/(5.8e7*f))*1000 size=0.08 if skin/3<size then size=skin/3 end
 for l=0,layers-1 do for k=0,rows-1 do
  r=inner+(l+0.5)*outer z=(k-(rows-1)/2)*outer
  mi_addnode(r-d/2,z) mi_addnode(r+d/2,z) mi_addarc(r-d/2,z,r+d/2,z,180,10) mi_addarc(r+d/2,z,r-d/2,z,180,10)
  mi_addblocklabel(r,z) mi_selectlabel(r,z) mi_setblockprop("Cu",0,size,"c",0,1,1) mi_clearselected()
 end end
 mi_saveas("coil.fem") mi_analyze(1) mi_loadsolution()
 i,v,l=mo_getcircuitproperties("c")
 write(handle,f," ",re(v/i)," ",re(l/i)*1e6,"\n")
 mo_close() mi_close()
end
closefile(handle)
quit()
