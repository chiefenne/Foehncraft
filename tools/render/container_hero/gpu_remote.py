"""Renders the video on an NVIDIA GPU of another machine and encodes it here.

    python3 tools/render/container_hero/gpu_remote.py HOST --gpu NAME [--test]

Runs on the machine that has the frames (target/hero/frames, the coil shapes
in target/hero/coil) and ffmpeg. The video is encoded on HOST, so that only
the finished files come back. HOST is reached by ssh and needs rsync,
python3 with venv, and an NVIDIA driver; no root rights. All dependencies go
into ~/.venv there: the Python packages (numpy, matplotlib, pillow,
imageio-ffmpeg for its ffmpeg) when they are missing, and on the first call Blender 4.5 LTS from download.blender.org
(about 380 MB, checksum checked). The files of the render go to
~/hero-render; nothing else is changed. `--gpu` is a part of the card's name or
its UUID; a card in use is refused. `--test` stops after five stills and the
estimate of the whole render. A call that was interrupted goes on where it
stopped. The video is 4K (3840 x 2160) with 16 samples a pixel, about 20 to
35 s a picture on a Quadro RTX 4000, and differs from 128 samples by about
two grey levels of 255. `--samples 128 --look '{}'` is the full quality and
five times as slow; `--size`, `--samples`, `--look` and `--fps` set it.

One line per step, PASS or FAIL; the video is in target/hero/gpu/hero.mp4.
"""

from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
import sys
import tempfile
import time
import zlib

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
BLENDER = "4.5.18"
URL = "https://download.blender.org/release/Blender4.5"
AWAY = "hero-render"      # below the home folder of the other machine

results = []


def step(name, action):
    start = time.time()
    try:
        ok, what = True, action()
    except (RuntimeError, OSError) as error:
        ok, what = False, str(error)
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<26} {what}  [{time.time() - start:.0f} s]", flush=True)
    if not ok:
        print(f"\n{results.count(False)} OF {len(results)} STEPS FAILED: {name}")
        sys.exit(1)


def call(command, **more):
    done = subprocess.run(command, capture_output=True, text=True, check=False, **more)
    if done.returncode:
        lines = (done.stderr or done.stdout).strip().splitlines()
        raise RuntimeError(lines[-1] if lines else f"{command[0]} ended with {done.returncode}")
    return done.stdout


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("host")
    ap.add_argument("--gpu", required=True)
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--size", default="3840x2160")
    ap.add_argument("--samples", type=int, default=16)
    ap.add_argument("--look", help="quality settings as JSON, default movie.VIDEO_LOOK; '{}' is the full look of the stills")
    ap.add_argument("--fps", type=int, default=24)
    ap.add_argument("--work", default=os.path.join(ROOT, "target", "hero"))
    a = ap.parse_args()
    frames, coil, out = (os.path.join(a.work, n) for n in ("frames", "coil", "gpu"))
    sys.path.insert(0, ROOT)
    from tools.render.container_hero import movie

    def there(script):
        return call(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", "-o", "ServerAliveInterval=30",
                     a.host, "bash -s"], input="set -e\n" + script)

    def copy(source, target, *more):
        # -z: the frames are stored uncompressed and shrink to less than half
        command = ["rsync", "-az", "--exclude", "__pycache__", *more, source, target]
        with tempfile.TemporaryFile("w+") as errors:
            running = subprocess.Popen(command, stdout=subprocess.DEVNULL, stderr=errors)
            start = time.time()
            while running.poll() is None:
                time.sleep(1)
                if int(time.time() - start) % 60 == 59:
                    print(f"      {time.strftime('%H:%M')}  copying, {(time.time() - start) / 60:.0f} min", flush=True)
            if running.returncode:
                errors.seek(0)
                lines = errors.read().strip().splitlines()
                raise RuntimeError(lines[-1] if lines else f"rsync ended with {running.returncode}")

    card = {}
    home = f"$HOME/{AWAY}"
    blender = f"$HOME/.venv/blender-{BLENDER}-linux-x64/blender"
    python = "$HOME/.venv/bin/python"
    look = json.dumps(movie.VIDEO_LOOK) if a.look is None else a.look
    tag = f"{a.size}-{a.samples}-{a.fps}-{zlib.crc32(look.encode()):08x}"      # one folder per quality
    quality = f"--device gpu --size {a.size} --samples {a.samples} --fps {a.fps} --look {shlex.quote(look)}"

    def movie_there(what, folder, more=""):
        return (f"cd {home}/code && CUDA_VISIBLE_DEVICES={card['uuid']} {python} -m tools.render.container_hero.movie "
                f"{what} {home}/frames {home}/coil {home}/{folder} --blender {blender} {quality} {more}")

    def gpu():
        rows = [[v.strip() for v in line.split(",")] for line in
                there("nvidia-smi --query-gpu=name,uuid,memory.used --format=csv,noheader,nounits").splitlines()]
        found = [r for r in rows if a.gpu.lower() in r[0].lower() or r[1].startswith(a.gpu)]
        if len(found) != 1:
            raise RuntimeError(f"--gpu {a.gpu!r} matches {len(found)} of: " + ", ".join(r[0] for r in rows))
        name, card["uuid"], used = found[0]
        running = there(f"cat {home}/video.pid 2>/dev/null || true").strip()
        ours = running and there(f"kill -0 {running} 2>/dev/null && echo y || true").strip()
        if int(used) > 1000 and not ours:
            raise RuntimeError(f"{name} is in use ({used} MiB)")
        return f"{name}, {used} MiB used"

    def tools():
        return there(f"""
            [ -x {python} ] || python3 -m venv $HOME/.venv
            {python} -c 'import numpy, PIL, matplotlib' 2>/dev/null || {python} -m pip install --quiet numpy matplotlib pillow
            {python} -c 'import imageio_ffmpeg' 2>/dev/null || {python} -m pip install --quiet imageio-ffmpeg
            mkdir -p {home}/code/tools/render
            cd {home}
            if [ ! -x {blender} ]; then
                curl -sSfLO {URL}/blender-{BLENDER}-linux-x64.tar.xz
                curl -sSfL {URL}/blender-{BLENDER}.sha256 | grep linux-x64.tar.xz | sha256sum -c --quiet
                tar xf blender-{BLENDER}-linux-x64.tar.xz -C $HOME/.venv
                rm blender-{BLENDER}-linux-x64.tar.xz
            fi
            {python} -c 'import numpy, PIL, matplotlib; print("numpy", numpy.__version__, end=", ")'
            {blender} --version | head -1
        """).strip().splitlines()[-1] + " (all in ~/.venv)"

    def data():
        if not os.path.isfile(os.path.join(frames, "frames.json")):
            raise RuntimeError(f"no frames in {frames}: see recipe 588")
        copy(os.path.join(ROOT, "tools", "__init__.py"), f"{a.host}:{AWAY}/code/tools/")
        copy(os.path.join(ROOT, "tools", "render", "container_hero"), f"{a.host}:{AWAY}/code/tools/render/")
        copy(frames + "/", f"{a.host}:{AWAY}/frames/")
        copy(coil + "/", f"{a.host}:{AWAY}/coil/")
        return f"{len(os.listdir(frames))} files of the run"

    def stills():
        there(f"rm -rf {home}/test && " + movie_there("stills", "test"))
        log = there(f"cat {home}/test/stills/render.log")
        device = [line[7:] for line in log.splitlines() if line.startswith("DEVICE ")]
        seconds = [float(line.split()[-2]) for line in log.splitlines() if line.startswith("PICTURE ")]
        if not device or len(seconds) < 2:
            raise RuntimeError(f"no pictures from the GPU, see {a.host}:{AWAY}/test/stills/render.log")
        copy(f"{a.host}:{AWAY}/test/stills/", os.path.join(out, "stills") + "/", "--exclude", "vdb")
        each = sum(seconds[1:]) / len(seconds[1:])        # the first one loads the kernels
        pictures = len(movie.plan(a.fps, (16, 9), 1))
        return (f"{len(seconds)} stills on {device[0]}, {each:.0f} s each: the video ({pictures} pictures) "
                f"takes about {pictures * each / 3600.0:.1f} h")

    def video():
        pictures = len(movie.plan(a.fps, (16, 9), 1))
        start = movie_there("video", f"out-{tag}")
        there(f"""
            if ! kill -0 $(cat {home}/video.pid 2>/dev/null) 2>/dev/null; then
                rm -f {home}/video.status
                nohup sh -c {shlex.quote(start + f'; echo $? > {home}/video.status')} > {home}/video.log 2>&1 < /dev/null &
                echo $! > {home}/video.pid
            fi
        """)
        lost = 0.0                    # since when the connection is gone
        while True:
            time.sleep(60)
            try:
                state = there(f"ls {home}/out-{tag}/video/*.png 2>/dev/null | wc -l; cat {home}/video.status 2>/dev/null || echo running").split()
            except RuntimeError as error:     # the render goes on without us: wait for the network
                lost = lost or time.time()
                if time.time() - lost > 3600.0:
                    raise
                print(f"      {time.strftime('%H:%M')}  no connection, trying again ({error})", flush=True)
                continue
            lost = 0.0
            print(f"      {time.strftime('%H:%M')}  {state[0]} of {pictures} pictures", flush=True)
            if state[1] != "running":
                break
        if state[1] != "0" or int(state[0]) < pictures:
            raise RuntimeError(f"{state[0]} of {pictures}, see {a.host}:{AWAY}/out-{tag}/video/render.log; call again to go on")
        return f"{state[0]} pictures"

    def encoded():
        there(f"""
            export FFMPEG=$({python} -c 'import imageio_ffmpeg; print(imageio_ffmpeg.get_ffmpeg_exe())')
            cd {home}/code
            {python} -m tools.render.container_hero.movie encode {home}/frames {home}/coil {home}/out-{tag} --fps {a.fps} --mp4-only
        """)
        os.makedirs(out, exist_ok=True)
        for name in ("hero.mp4", "hero.jpg"):
            copy(f"{a.host}:{AWAY}/out-{tag}/{name}", os.path.join(out, name))
        movie.web(out)
        size = os.path.getsize(os.path.join(out, "hero.mp4")) / 1e6
        return f"{os.path.relpath(os.path.join(out, 'hero.mp4'), ROOT)}, {size:.1f} MB"

    step("the GPU", gpu)
    step("dependencies there", tools)
    step("copy the run there", data)
    step("test stills", stills)
    if not a.test:
        step("render the video", video)
        step("encode and copy back", encoded)
    print(f"\nALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
