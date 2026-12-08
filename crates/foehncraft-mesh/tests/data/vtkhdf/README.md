# VTKHDF fixtures

Written by KoflCraft (PR #38 of chiefenne/KoflCraft, the blocked VTKHDF
writer), an independent writer of the blocked layout: VTKHDF 2.4,
`PartitionedDataSetCollection`, block `internal` with one partition per
block of owned cells plus a ghost layer, one `PolyData` block per patch.

- `box4.vtkhdf`, `box4.vtu`: KoflCraft's box-4 fixture exported both ways
  (4 cells, 6 patches, the `koflcraft_*` digests as root attributes).
- `channel.vtkhdf`, `channel.vtu`, `channel-mesh-evidence.json`: a straight
  channel of 776 cells in one block, patches `inlet`, `outlet` and `walls`;
  the evidence file lists the SHA-256 of `channel.vtkhdf` (KoflCraft calls
  it `foehncraft.vtkhdf`) and the summary the reader must reproduce.

Read by `tests/vtkhdf_read.rs` and the corpus of `tests/broken_inputs.rs`.

## h5py/

Written by h5py 3.16 (HDF5 2.0) with `h5py/make.py` (each case is a
function there; run `python3 make.py OUT_DIR NAME` to write one again).
A strip of tetrahedra (8 to 600 cells) with `Type` in every string form
h5py writes (fixed null-terminated, null-padded, space-padded, UTF-8,
variable-length, a 1-element array, a committed datatype, dense and huge
attributes) and deflate-compressed datasets in the chunk indexes of HDF5
1.8 to 2.0 (B-tree v1, single chunk, extensible array, B-tree v2, libver
`v110` and `latest`). `type_missing` and `type_number` must be refused.
Read by `h5py_files_read` in `tests/vtkhdf_read.rs`.
