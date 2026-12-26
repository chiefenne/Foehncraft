"""The hero video of the loaded container: the plan of its pictures, the
renderer, the captions and the video files.

    python3 -m tools.render.container_hero.movie stills FRAMES COIL OUT [--blender PATH]
    python3 -m tools.render.container_hero.movie video  FRAMES COIL OUT [--blender PATH]
    python3 -m tools.render.container_hero.movie encode FRAMES COIL OUT

FRAMES is the folder of fields.py, COIL the output of `structure.coilcurve`
of relief_valve_coil.toml, OUT the folder of the pictures and videos.
`stills` renders the few pictures that show the look (`--first`: only
the first), `video` every picture
of the plan (it goes on where it stopped), `encode` writes the captions on
the pictures and makes hero.mp4, hero.webm, hero.webp (900 wide,
for the README) and the poster hero.jpg from them.

The video is 1280 x 720 at 24 frames per second with 4 samples a pixel and
denoising (VIDEO_LOOK), about two hours on 8 cores (`--device gpu` uses
NVIDIA GPUs, gpu_remote.py renders on another machine); `--fps`, `--size`,
`--samples` and `--look` change it. `stills` are 1920 x 1080 with 256
samples.

The plan: the container whole, its near wall fades away; the flame grows
from the kernel (fast forward); the last milliseconds in slow motion, the
flame turns into a detonation and the plate lifts; the same milliseconds
again from close to the plate and its springs. Every caption gives the time
of the run.
"""

import json
import os
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# cameras (position, target, lens in mm), axes of the picture. The pictures
# keep the container in the right half and in the middle band of the height:
# the landing page lays a text panel over the lower left and cuts the top
# and the bottom on wide screens (SHIFT moves the picture on the film).
WIDE_A = ((9.6, -17.6, 5.6), (2.75, 0.0, 1.42), 46.0)
WIDE_B = ((7.2, -16.9, 4.8), (2.9, 0.0, 1.42), 46.0)
WIDE_C = ((5.4, -16.0, 4.3), (3.05, 0.0, 1.45), 46.0)
NEAR_A = ((1.0, -4.3, 3.62), (3.0, 0.0, 2.80), 40.0)
NEAR_B = ((1.7, -4.1, 3.46), (3.0, 0.0, 2.80), 40.0)
SHIFT = (-0.2, 0.0)

# the parts of the video: (name, seconds, camera from, camera to, time of
# the run from, to (s), wall from, to)
PARTS = (
    ("whole", 2.4, WIDE_A, WIDE_B, 0.0, 0.0, 1.0, 0.0),
    ("flame", 4.6, WIDE_B, WIDE_C, 0.0, 0.0262, 0.0, 0.0),
    ("detonation", 6.4, WIDE_C, WIDE_C, 0.0262, 0.0308, 0.0, 0.0),
    ("plate", 5.2, NEAR_A, NEAR_B, 0.0272, 0.0330, 0.0, 0.0),
)

# the camera closes its aperture as the gas gets brighter: stops over the time of the run (s)
EXPOSURE = ((0.0270, 0.0), (0.0292, -1.1))

# the video trades light samples for time: the denoiser removes the noise,
# and eight samples gave the same picture as four
VIDEO_LOOK = {"noise": 0.2, "bounces": 3, "step_rate": 3}

STILLS = (
    ("still_1_container", "whole", 0.9),
    ("still_2_flame", "flame", 0.97),
    ("still_3_detonation", "detonation", 0.62),
    ("still_4_far_wall", "detonation", 0.80),
    ("still_5_plate", "plate", 0.55),
)


def smooth(u):
    return u * u * (3.0 - 2.0 * u)


def mix(a, b, u):
    return [(1.0 - u) * x + u * y for x, y in zip(a, b)]


def run_time(name, u, t0, t1):
    """The time of the run at the share u of a part. The flame grows
    exponentially, so the fast forward runs fastest at its start."""
    if name == "flame":
        return t0 + (t1 - t0) * (1.0 - (1.0 - u) ** 2.2)
    return t0 + (t1 - t0) * u


def job(name, u, size, samples):
    for part, seconds, c0, c1, t0, t1, w0, w1 in PARTS:
        if part == name:
            s = smooth(u)
            camera = [mix(c0[0], c1[0], s), mix(c0[1], c1[1], s), (1.0 - s) * c0[2] + s * c1[2]]
            wall = w0 + (w1 - w0) * smooth(min(1.0, max(0.0, (u - 0.3) / 0.55))) if w0 != w1 else w0
            t = run_time(part, u, t0, t1)
            stops = float(np.interp(t, [e[0] for e in EXPOSURE], [e[1] for e in EXPOSURE]))
            return {"part": part, "share": u, "time": t, "camera": camera, "wall": wall, "shift": list(SHIFT),
                    "exposure": stops, "size": list(size), "samples": samples}
    raise KeyError(name)


def plan(fps, size, samples):
    jobs = []
    for part, seconds, *_ in PARTS:
        n = int(round(seconds * fps))
        for k in range(n):
            jobs.append(job(part, k / max(n - 1, 1), size, samples))
    return jobs


def blender(path=None):
    for candidate in (path, os.environ.get("BLENDER"), shutil.which("blender"),
                      "/Applications/Blender.app/Contents/MacOS/Blender"):
        if candidate and os.path.isfile(candidate):
            return candidate
    sys.exit("no Blender: give --blender PATH or set BLENDER (Blender 4.5 LTS)")


def render(exe, frames, coil, jobs, work, look=None, threads=None, device=None):
    os.makedirs(work, exist_ok=True)
    path = os.path.join(work, "jobs.json")
    with open(path, "w") as f:
        json.dump({"look": look or {}, "pictures": jobs}, f, indent=1)
    command = [exe, "-b", "--factory-startup", "--python-exit-code", "1", "--python", os.path.join(HERE, "scene.py"), "--",
               "--frames", frames, "--coil", coil, "--jobs", path, "--scratch", os.path.join(work, "vdb")]
    if threads:
        command += ["--threads", str(threads)]
    if device:
        command += ["--device", device]
    with open(os.path.join(work, "render.log"), "a") as log:
        done = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
    return done.returncode


def fonts():
    from matplotlib import get_data_path
    from PIL import ImageFont

    folder = os.path.join(get_data_path(), "fonts", "ttf")
    return lambda name, size: ImageFont.truetype(os.path.join(folder, name), size)


CAPTIONS = {
    "whole": "A loaded container, hydrogen and air inside",
    "flame": "The flame grows from a spark",
    "detonation": "The flame turns into a detonation",
    "plate": "The relief plate lifts on its four springs",
}


def caption(src, dst, j, lift, font):
    """The picture with the time of the run, the lift of the plate and the
    line that says what it is, inside the middle band of the height."""
    from PIL import Image, ImageDraw

    im = Image.open(src).convert("RGB")
    w, h = im.size
    k = h / 1080.0
    d = ImageDraw.Draw(im, "RGBA")
    mono, sans = font("DejaVuSansMono.ttf", int(31 * k)), font("DejaVuSans.ttf", int(27 * k))
    small = font("DejaVuSans.ttf", int(21 * k))
    x, y = int(0.972 * w), int(0.198 * h)
    edge = {"stroke_width": max(1, int(2.5 * k)), "stroke_fill": (6, 8, 11, 235)}
    clock = f"t = {j['time'] * 1e3:5.2f} ms"
    d.text((x, y), clock, font=mono, fill=(236, 240, 245, 255), anchor="ra", **edge)
    left = x - d.textlength(clock, font=mono) - int(34 * k)
    d.text((left, y), f"plate lift {lift * 1e3:3.0f} mm", font=mono, fill=(170, 180, 195, 255), anchor="ra", **edge)
    d.text((x, y + int(44 * k)), CAPTIONS[j["part"]], font=sans, fill=(92, 225, 230, 255), anchor="ra", **edge)
    d.text((x, int(0.805 * h)), "Foehncraft · a demonstration, not a validated blast", font=small,
           fill=(200, 208, 218, 255), anchor="rs", **edge)
    im.save(dst, quality=95)


def lifts(frames):
    with open(os.path.join(frames, "frames.json")) as f:
        rows = sorted(json.load(f)["frames"], key=lambda e: e["time"])
    t, lift = np.array([e["time"] for e in rows]), np.array([e.get("lift", 0.0) for e in rows])
    return lambda time: float(np.interp(time, t, lift))


def ffmpeg():
    return [os.environ.get("FFMPEG", "ffmpeg"), "-y", "-loglevel", "error"]


def web(out):
    """hero.webm and hero.webp of the website, from hero.mp4."""
    source = ffmpeg() + ["-i", os.path.join(out, "hero.mp4")]
    subprocess.run(source + ["-c:v", "libvpx-vp9", "-pix_fmt", "yuv420p", "-crf", "32", "-b:v", "0",
                             os.path.join(out, "hero.webm")], check=True)
    subprocess.run(source + ["-vf", "fps=12,scale=900:-2:flags=lanczos", "-c:v", "libwebp", "-lossless", "0", "-q:v", "62",
                             "-loop", "0", os.path.join(out, "hero.webp")], check=True)


def encode(frames, out, fps, mp4_only=False):
    work = os.path.join(out, "video")
    with open(os.path.join(work, "jobs.json")) as f:
        jobs = json.load(f)["pictures"]
    lift, font = lifts(frames), fonts()
    titled = os.path.join(out, "titled")
    os.makedirs(titled, exist_ok=True)
    for n, j in enumerate(jobs):
        j["out"] = os.path.join(work, os.path.basename(j["out"]))     # also when another machine rendered them
        if not os.path.isfile(j["out"]):
            sys.exit(f"picture {n} of {len(jobs)} is missing: {j['out']}")
        caption(j["out"], os.path.join(titled, f"{n:05d}.png"), j, lift(j["time"]), font)
    pattern = os.path.join(titled, "%05d.png")
    mp4 = os.path.join(out, "hero.mp4")
    subprocess.run(ffmpeg() + ["-framerate", str(fps), "-i", pattern, "-c:v", "libx264", "-pix_fmt", "yuv420p",
                               "-crf", "21", "-preset", "slow", "-movflags", "+faststart", mp4], check=True)
    if not mp4_only:
        web(out)
    poster = min(range(len(jobs)), key=lambda n: (jobs[n]["part"] != "detonation", abs(jobs[n]["share"] - 0.62)))
    from PIL import Image

    Image.open(os.path.join(titled, f"{poster:05d}.png")).convert("RGB").save(os.path.join(out, "hero.jpg"), quality=88)
    names = "hero.mp4, hero.jpg" if mp4_only else "hero.mp4, hero.webm, hero.webp, hero.jpg"
    print(f"{len(jobs)} pictures, {len(jobs) / fps:.1f} s: {names} in {out}")


def option(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def main():
    names = ("--blender", "--fps", "--size", "--samples", "--threads", "--look", "--still", "--device")
    args = []
    skip = False
    for a in sys.argv[1:]:
        if skip:
            skip = False
        elif a in names:
            skip = True
        elif a.startswith("--"):
            continue
        else:
            args.append(a)
    if len(args) != 4 or args[0] not in ("stills", "video", "encode"):
        sys.exit(__doc__)
    what, frames, coil, out = args
    frames, coil, out = (os.path.abspath(p) for p in (frames, coil, out))
    fps = int(option("--fps", "24"))
    size = tuple(int(v) for v in option("--size", "1280x720" if what == "video" else "1920x1080").split("x"))
    look = json.loads(option("--look", json.dumps(VIDEO_LOOK) if what == "video" else "{}"))
    threads = option("--threads")
    device = option("--device")
    if what == "encode":
        encode(frames, out, fps, "--mp4-only" in sys.argv)
        return
    exe = blender(option("--blender"))
    if what == "stills":
        samples = int(option("--samples", "256"))
        jobs = []
        chosen = [s for s in STILLS if option("--still", "") in s[0]]
        for name, part, u in chosen[:1] if "--first" in sys.argv else chosen:
            j = job(part, u, size, samples)
            j["out"] = os.path.join(out, "stills", name + ".png")
            jobs.append(j)
        work = os.path.join(out, "stills")
        status = render(exe, frames, coil, jobs, work, look, threads, device)
        lift, font = lifts(frames), fonts()
        for j in jobs:
            if os.path.isfile(j["out"]):
                caption(j["out"], j["out"][:-4] + ".jpg", j, lift(j["time"]), font)
                print(j["out"][:-4] + ".jpg")
        sys.exit(status)
    samples = int(option("--samples", "4"))
    jobs = plan(fps, size, samples)
    work = os.path.join(out, "video")
    for n, j in enumerate(jobs):
        j["out"] = os.path.join(work, f"{n:05d}.png")
    sys.exit(render(exe, frames, coil, jobs, work, look, threads, device))


if __name__ == "__main__":
    main()
