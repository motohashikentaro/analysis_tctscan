
import struct
from pathlib import Path

data = Path("/home/motohashi/work/analysis_tctscan/data/scan_20261021_154341_2dYX/C1--scan--00000.trc").read_bytes()
base = data.index(b"WAVEDESC")

order = struct.unpack_from("<H", data, base + 34)[0]
fmt = "<" if order == 1 else ">"

fixed = struct.unpack_from(fmt + "h", data, base + 332)[0]
vernier = struct.unpack_from(fmt + "f", data, base + 336)[0]
probe = struct.unpack_from(fmt + "f", data, base + 328)[0]

# FIXED_VERT_GAINをV/divに変換
mantissa = [1, 2, 5][fixed % 3]
scale = mantissa * 10**(fixed // 3 - 6)

print(f"Fixed scale: {scale * 1000:g} mV/div")
print(f"Vertical vernier: {vernier}")
print(f"Probe attenuation: {probe}")


vertical_offset = struct.unpack_from(fmt + "f", data, base + 160)[0]
acq_vert_offset = struct.unpack_from(fmt + "f", data, base + 340)[0]

print(f"Vertical offset: {vertical_offset} V")
print(f"Acquisition vertical offset: {acq_vert_offset} V")


