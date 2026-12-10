"""Check the exact center density of every archived clock-cell trial."""
from fractions import Fraction
import gzip
from pathlib import Path
import runpy
import struct


def main():
    cell = Path(__file__).resolve().parents[1] / "2026-11-19-square-tiled-group"
    reference = runpy.run_path(str(cell / "verify_clock_cell.py"))
    with gzip.open(reference["CERTIFICATE"], "rb") as stream:
        assert stream.read(8) == b"ABP1v001"
        side, count = struct.unpack("<2H", stream.read(4))
        assert (side, count) == (24, 10)
        mesh = reference["triangles"](side)
        center = (side // 2) * (side + 1) + side // 2
        assert reference["vertex"](side // 2, side // 2, side) == (side**3 // 2,) * 2
        decode = struct.Struct("<" + "i" * (6 * (side**2 - 1)))
        ratios = []
        for _ in range(count**2):
            data = decode.unpack(stream.read(decode.size))
            entries = reference["traces"](side, data)[center]
            center_density = sum(a*a + 3*b*b for a, b in entries)
            mass = reference["moments"](side, mesh, data)[1]
            ratios.append(Fraction(center_density, 1) / mass)
        assert stream.read(1) == b""
    assert min(ratios) > Fraction(13, 10)
    print(f"{len(ratios)} trials have center density greater than 13/10 times cell mean.")
    print(f"Exact minimum: {min(ratios)}")


if __name__ == "__main__":
    main()
