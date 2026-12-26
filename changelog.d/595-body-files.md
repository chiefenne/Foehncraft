- **Bodies straight from CAD.** `[[immersed.body]] shape = "surface"` reads
  STEP and MurmelCraft's surface file besides STL (`"stl"` stays as a name),
  and so do surface data, injector drawings, SPH shapes and `mesh.surface`.
  Named faces and painted patches can carry their own conditions. The log says
  what was read, in which unit and how large it is (IMM010). A surface file that
  states its unit (`length_unit`) is read in it.
- **An STL is in millimetres by default** from case format 0.8 (`sph-0.2` for
  SPH) on. **Older case files keep metres** and say so in the log; set `scale = 1` for a file in metres.
  The tools `mesh.surface` and the Rust function `surface::file::read` have the
  new default at once; `Surface::read_stl` is gone.
