// T-junction for the thermal-mixing LES show case (step 37, LES8): main
// pipe D = 0.1 m from x = 0 to 0.8 m, branch d = 0.05 m from y = 0.25 m
// down into the main pipe at x = 0.2 m; tetrahedra (converted into
// polyhedra by the flow solver, `polyhedral = true`).
//
//   gmsh -3 examples/meshes/tjunction_les.geo -setnumber h 0.005 -format msh41 \
//       -o examples/meshes/tjunction_les.msh
//
// About 46 000 polyhedra after the conversion (the file, 11 MB, is not
// committed: tools/check/les_tjunction.py makes it). Gmsh's own
// optimisation is used: with the Netgen optimisation, or none, the
// polyhedral conversion left a face whose centre distance points against
// its normal (GEN001).
SetFactory("OpenCASCADE");
DefineConstant[ h = 0.005 ];
Mesh.MeshSizeMax = h;
Mesh.MeshSizeMin = h / 4;
Mesh.MeshSizeFromCurvature = 0;
Mesh.MshFileVersion = 4.1;
Mesh.Optimize = 1;

Cylinder(1) = {0, 0, 0, 0.8, 0, 0, 0.05};
Cylinder(2) = {0.2, 0, 0, 0, 0.25, 0, 0.025};
BooleanUnion(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };

eps = 1e-6;
in_main()   = Surface In BoundingBox{-eps, -1, -1, eps, 1, 1};
outlet()    = Surface In BoundingBox{0.8 - eps, -1, -1, 0.8 + eps, 1, 1};
in_branch() = Surface In BoundingBox{0, 0.25 - eps, -1, 1, 0.25 + eps, 1};
all()       = Boundary{ Volume{3}; };
wall()      = all();
wall() -= in_main();
wall() -= outlet();
wall() -= in_branch();
Physical Surface("inlet_main") = in_main();
Physical Surface("outlet") = outlet();
Physical Surface("inlet_branch") = in_branch();
Physical Surface("wall") = wall();
Physical Volume("fluid") = {3};
