- **Broken STL bodies can be repaired.** `mesh.heal` writes a repaired copy of
  a surface: near points joined, duplicates out, every piece wound the right
  way; with `all` also holes filled, fins and small loose pieces removed and
  crossings cut. The solids of the file stay, a hole closed flat becomes a
  solid of its own. A run still repairs nothing by itself. `mesh.surface`
  lists what can be repaired, with the same codes as KoflCraft's `kofl heal`
  and MurmelCraft's Heal step.
- **Fixed: a cavity wound like the outside passed the surface check** and
  counted as solid in the flow. It is IMM008 now.
- The search tree, exact tests, winding number, signed distance and STL reader
  are the crate `mesh-query`, shared with KoflCraft and MurmelCraft. Results
  are the same bit for bit.
