"""Convertit un fichier .wav en .bin lisible par duplex (double 64 bits, mono, sans en-tête).

Usage : python wav2bin.py <entree.wav> [sortie.bin] [fs]
  fs : fréquence d'échantillonnage cible (défaut 44100), le signal est rééchantillonné si besoin.
"""
import sys
from math import gcd

import numpy as np
from scipy.io import wavfile
from scipy.signal import resample_poly


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else src.rsplit(".", 1)[0] + ".bin"
    fs_out = int(sys.argv[3]) if len(sys.argv) > 3 else 44100

    fs_in, x = wavfile.read(src)
    # Entiers PCM -> [-1, 1[ (même convention que les fichiers de data/ : int16 / 32768)
    if np.issubdtype(x.dtype, np.integer):
        x = x / float(-np.iinfo(x.dtype).min)
    x = x.astype(np.float64)
    if x.ndim > 1:
        x = x.mean(axis=1)  # stéréo -> mono
    if fs_in != fs_out:
        g = gcd(fs_in, fs_out)
        x = resample_poly(x, fs_out // g, fs_in // g)

    x.astype("<f8").tofile(dst)
    print(f"{src} ({fs_in} Hz) -> {dst} ({fs_out} Hz, {len(x)} échantillons, {len(x) / fs_out:.2f} s)")


if __name__ == "__main__":
    main()
