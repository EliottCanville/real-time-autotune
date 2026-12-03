import sys
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.io import wavfile

def read_bin_file(filepath):
    try:
        data = np.fromfile(filepath, dtype=np.float64)
        return data
    except FileNotFoundError:
        print(f"Erreur : Fichier introuvable {filepath}")
        return None

def determine_type(filename):
    name = filename.lower()
    if "f0" in name: return "f0"
    elif "fft" in name or "dft" in name or "spectrum" in name: return "fft"
    elif "autocorr" in name or "ac" in name: return "autocorr"
    # Capture 'out', 'in', 'audio', 'synthesis'
    elif "out" in name or "in" in name or "audio" in name or "synthesis" in name: return "audio"
    else: return "audio"

def plot_single_file(filename, data, data_type, fs, buffer_size, markers=None):
    plt.figure(figsize=(10, 5)) 
    
    if data_type == 'audio':
        t = np.arange(len(data)) / fs
        wav_name = filename.replace('.bin', '.wav')
        
        # Normalisation pour export WAV propre
        max_val = np.max(np.abs(data))
        data_norm = data / max_val if max_val > 0 else data
        wavfile.write(wav_name, fs, (data_norm * 32767).astype(np.int16))
        print(f" -> Export Audio : {wav_name}")

        plt.plot(t, data, linewidth=0.5, label='Signal')
        plt.title(f"Signal Audio : {filename}")
        plt.xlabel("Temps (s)")
        plt.ylabel("Amplitude")
        plt.ylim([-1.1, 1.1])
        plt.grid(True, alpha=0.3)
        
        # Zoom sur une jonction de buffer (ex: autour de 2048 échantillons)
        # pour voir la discontinuité de phase si on le souhaite
        if len(data) > 3000:
             plt.axes([0.65, 0.6, 0.2, 0.25])
             zoom_center = 32768 # Fin du 2eme buffer (si buffer=1024)
             width = 100
             plt.plot(np.arange(zoom_center-width, zoom_center+width), 
                      data[zoom_center-width:zoom_center+width], 'r.-', linewidth=1, markersize=2)
             plt.title("Zoom Jonction Buffer")
             plt.yticks([])

    elif data_type == 'f0':
        hop_time = buffer_size / fs
        t = np.arange(len(data)) * hop_time
        plt.plot(t, data, '.-', markersize=3, linewidth=1, color='tab:blue')
        plt.title(f"Suivi de f0 : {filename}")
        plt.grid(True, which='both', alpha=0.3)
        plt.ylim([0, 600])

    # ... (FFT et Autocorr inchangés) ...
    elif data_type == 'fft':
        n_bins = len(data)
        freqs = np.linspace(0, fs/2, n_bins)
        plt.plot(freqs, data, color='tab:purple')
        plt.title(f"Spectre : {filename}")
        plt.grid(True, alpha=0.3)
        plt.xlim([0, 4000])

    elif data_type == 'autocorr':
        plt.plot(data, color='tab:orange')
        plt.title(f"Autocorrélation : {filename}")
        plt.grid(True)

    fig_name = filename.replace('.bin', '.png')
    plt.savefig(fig_name, dpi=150, bbox_inches='tight') 
    plt.close()
    print(f" -> Figure sauvegardée : {fig_name}")

def main():
    if len(sys.argv) < 2:
        print("Usage: python plot_dump.py <fichier.bin> [fs] [buffer_size]")
        sys.exit(1)

    filename = sys.argv[1]
    fs = int(sys.argv[2]) if len(sys.argv) > 2 else 44100
    buffer_size = int(sys.argv[3]) if len(sys.argv) > 3 else 1024

    if not os.path.exists(filename):
        print(f"Erreur : Le fichier {filename} n'existe pas.")
        sys.exit(1)

    data_type = determine_type(filename)
    print(f"Traitement de {filename} | Type: {data_type} | Fs: {fs}")

    data = read_bin_file(filename)
    if data is not None:
        plot_single_file(filename, data, data_type, fs, buffer_size)

if __name__ == "__main__":
    main()