"""The GPU a CUDA run will use, as the check scripts print it.

`nvidia-smi` lists every GPU in PCI bus order, but a CUDA program sees only
those of CUDA_VISIBLE_DEVICES and numbers them fastest first (unless
CUDA_DEVICE_ORDER=PCI_BUS_ID). `selected(out)` takes the output of

    nvidia-smi --query-gpu=index,uuid,name,compute_cap --format=csv,noheader

and returns (name, compute capability, note) of the GPU the run will use:
the one CUDA_VISIBLE_DEVICES names by its UUID (GPU-...), or by its index
when CUDA_DEVICE_ORDER=PCI_BUS_ID or the machine has one GPU. Otherwise it
names the first GPU and says in the note that CUDA may pick another one.
"""

import os

QUERY = ["nvidia-smi", "--query-gpu=index,uuid,name,compute_cap", "--format=csv,noheader"]


def selected(out):
    gpus = [[x.strip() for x in line.split(",")] for line in out.strip().splitlines() if line.strip()]
    if not gpus:
        raise ValueError("nvidia-smi listed no GPU")
    wanted = os.environ.get("CUDA_VISIBLE_DEVICES", "").split(",")[0].strip()
    pci_order = os.environ.get("CUDA_DEVICE_ORDER", "") == "PCI_BUS_ID"
    if wanted.startswith(("GPU-", "MIG-")):
        for index, uuid, name, cc in gpus:
            if uuid.startswith(wanted) or wanted.startswith(uuid):
                return name, cc, f"selected by UUID, nvidia-smi index {index}"
        raise ValueError(f"CUDA_VISIBLE_DEVICES={wanted} matches no GPU of nvidia-smi")
    if wanted.isdigit():
        if len(gpus) == 1 or pci_order:
            for index, _, name, cc in gpus:
                if index == wanted:
                    return name, cc, f"CUDA_VISIBLE_DEVICES={wanted}"
            raise ValueError(f"CUDA_VISIBLE_DEVICES={wanted} matches no GPU of nvidia-smi")
        _, _, name, cc = gpus[0]
        return name, cc, (f"CUDA_VISIBLE_DEVICES={wanted} counts fastest first, so this name may be wrong: "
                          "select the GPU by its UUID (nvidia-smi -L)")
    if len(gpus) == 1:
        return gpus[0][2], gpus[0][3], "the only GPU"
    _, _, name, cc = gpus[0]
    return name, cc, f"first of {len(gpus)} GPUs; CUDA may pick another: set CUDA_VISIBLE_DEVICES to a UUID"
