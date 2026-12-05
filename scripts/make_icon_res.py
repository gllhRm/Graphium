import pathlib
import struct
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
LOGO_PNG = ROOT / "docs" / "logo.png"
ICO_PATH = ROOT / "assets" / "graphium.ico"
RES_PATH = ROOT / "build" / "graphium.res"

SIZES = [16, 32, 48, 64, 128, 256]


def render_png_frames(source_png: pathlib.Path, sizes: list[int]) -> list[tuple[int, bytes]]:
    """Resize source PNG to multiple square icon frames using System.Drawing."""
    temp_dir = ROOT / "build" / "ico_tmp"
    temp_dir.mkdir(parents=True, exist_ok=True)
    ps_script = f"""
Add-Type -AssemblyName System.Drawing
$src = [System.Drawing.Bitmap]::FromFile('{str(source_png).replace("'", "''")}')
foreach ($sz in @({','.join(str(s) for s in sizes)})) {{
    $bmp = New-Object System.Drawing.Bitmap($sz, $sz, [System.Drawing.Imaging.PixelFormat]::Format32bppArgb)
    $g = [System.Drawing.Graphics]::FromImage($bmp)
    $g.InterpolationMode = [System.Drawing.Drawing2D.InterpolationMode]::HighQualityBicubic
    $g.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::HighQuality
    $g.PixelOffsetMode = [System.Drawing.Drawing2D.PixelOffsetMode]::HighQuality
    $g.Clear([System.Drawing.Color]::Transparent)
    $g.DrawImage($src, 0, 0, $sz, $sz)
    $g.Dispose()
    $bmp.Save('{str(temp_dir).replace("'", "''")}\\icon_' + $sz + '.png', [System.Drawing.Imaging.ImageFormat]::Png)
    $bmp.Dispose()
}}
$src.Dispose()
"""
    subprocess.run(
        ["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", ps_script],
        check=True,
    )
    frames = []
    for sz in sizes:
        frames.append((sz, (temp_dir / f"icon_{sz}.png").read_bytes()))
    return frames


def write_ico(ico_path: pathlib.Path, frames: list[tuple[int, bytes]]) -> None:
    ico_path.parent.mkdir(parents=True, exist_ok=True)
    header = struct.pack("<HHH", 0, 1, len(frames))
    offset = 6 + 16 * len(frames)
    entries = bytearray()
    payload = bytearray()
    for sz, png_bytes in frames:
        dim = 0 if sz >= 256 else sz
        entries += struct.pack("<BBBBHHII", dim, dim, 0, 0, 1, 32, len(png_bytes), offset)
        payload += png_bytes
        offset += len(png_bytes)
    ico_path.write_bytes(header + entries + payload)


def res_record(res_type: int, res_id: int, data: bytes, mem_flags: int = 0x1030) -> bytes:
    type_bytes = struct.pack("<HH", 0xFFFF, res_type)
    name_bytes = struct.pack("<HH", 0xFFFF, res_id)
    header_size = 8 + len(type_bytes) + len(name_bytes) + 16
    pad_hdr = (4 - (header_size % 4)) % 4
    header = (
        struct.pack("<II", len(data), header_size + pad_hdr)
        + type_bytes
        + name_bytes
        + b"\x00" * pad_hdr
        + struct.pack("<IHHI", 0, mem_flags, 0x0409, 0)
        + struct.pack("<I", 0)
    )
    pad_data = (4 - (len(data) % 4)) % 4
    return header + data + (b"\x00" * pad_data)


def write_res(res_path: pathlib.Path, frames: list[tuple[int, bytes]]) -> None:
    res_path.parent.mkdir(parents=True, exist_ok=True)
    out = bytearray()
    # Standard 32-byte .res file header record
    out += struct.pack("<IIHHHHHHIHH", 0, 32, 0xFFFF, 0x0000, 0xFFFF, 0x0000, 0, 0, 0, 0, 0)[:32]
    out = bytearray(
        struct.pack("<II", 0, 32)
        + struct.pack("<HHHH", 0xFFFF, 0, 0xFFFF, 0)
        + struct.pack("<IHHI", 0, 0, 0, 0)
        + struct.pack("<I", 0)
    )
    grp_entries = bytearray()
    for idx, (sz, png_bytes) in enumerate(frames, start=1):
        out += res_record(3, idx, png_bytes)  # RT_ICON = 3
        dim = 0 if sz >= 256 else sz
        grp_entries += struct.pack("<BBBBHHIH", dim, dim, 0, 0, 1, 32, len(png_bytes), idx)
    grp_header = struct.pack("<HHH", 0, 1, len(frames)) + grp_entries
    out += res_record(14, 1, grp_header)  # RT_GROUP_ICON = 14
    res_path.write_bytes(bytes(out))


def main() -> int:
    if not LOGO_PNG.exists():
        print(f"Missing {LOGO_PNG}", file=sys.stderr)
        return 1
    frames = render_png_frames(LOGO_PNG, SIZES)
    write_ico(ICO_PATH, frames)
    write_res(RES_PATH, frames)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
