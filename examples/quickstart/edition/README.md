# The edition of the quick start

The [quick start](../../../docs/quickstart.md) promises that a reader gets the
numbers and the pictures of the page. That only holds if the page, the
programs, the input files, the numbers and the pictures belong together. Such
a set is an **edition**.

| File | What it holds |
|---|---|
| `edition.toml` | the three program versions, the input files, and the numbers the pages show |
| `views.json` | one entry for each picture, in the three repositories: what the window shows |
| `make.py` | computes the numbers, writes the view files, makes the pictures, packs the downloads |
| `../views/*.murmel` | the view files the reader opens. Written by `make.py`, not by hand |

**An edition changes only as a whole.** A new release of one program does not
touch it. When the pages should show newer programs, take the three releases
and do everything below again, then correct every number in the three pages:

- Foehncraft: `docs/quickstart.md`, `docs/quickstart-refine.md` (its numbers
  come from `../check.sh` and the commands on that page), and
  [gallery 528](../../../docs/gallery/energy.md#quickstart-t-junction)
- KoflCraft: `docs/quickstart.md`
- MurmelCraft: `docs/quickstart.md`

## Make one

Take the **released** programs, not your own build. Python 3.11 or newer, and
for the pictures Linux with `Xvfb`, `xdotool`, ImageMagick and a Vulkan driver
(`mesa-vulkan-drivers`).

```sh
export KOFL=…/kofl FOEHN=…/foehn MURMEL=…/murmel MURMELCRAFT=…/murmelcraft
python3 make.py run WORK                  # meshes and runs, about 5 minutes; compares with edition.toml
python3 make.py views WORK                # writes ../views/*.murmel
python3 make.py pictures WORK OUT         # all pictures, or name some
python3 make.py pack WORK OUT             # the two downloads
```

`WORK` is a new folder that looks like the one of the reader. `make.py` stops
if a program has another version than `edition.toml` says.

Each entry of `views.json` names in `_picture` the repository whose page shows
it. Copy the pictures to `docs/figures/quickstart/` here and in KoflCraft, and
to `docs/images/quickstart/` in MurmelCraft. Look at every one of them.

**The downloads** are made on GitHub: Actions ▸ *Quick start edition* ▸ Run
workflow, with *upload* checked
([quickstart-edition.yml](../../../.github/workflows/quickstart-edition.yml)).
The job computes both cases with the released programs, compares the numbers
and attaches two files to the Foehncraft release named in `edition.toml`:
`t-junction-<edition>.zip` (input files and view files) and
`t-junction-<edition>-finished.zip` (meshes and results). It never replaces a file that is
already there, so a changed edition needs a new number.
