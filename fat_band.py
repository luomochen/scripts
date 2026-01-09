
import argparse
import matplotlib.pyplot as plt
import numpy as np

def parse_fatband_file(filename):
    bands = []
    current_band = []

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                if line.startswith('# Band-Index'):
                    if current_band:
                        bands.append(np.array(current_band))
                        current_band = []
                continue
            tokens = line.split()
            if len(tokens) >= 3:
                k = float(tokens[0])
                energy = float(tokens[1])
                weight = float(tokens[2])
                current_band.append([k, energy, weight])
        if current_band:
            bands.append(np.array(current_band))
    return bands

def parse_band_file(filename):
    bands = []
    current_band = []

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                if line.startswith('# Band-Index'):
                    if current_band:
                        bands.append(np.array(current_band))
                        current_band = []
                continue
            tokens = line.split()
            if len(tokens) >= 2:
                k = float(tokens[0])
                energy = float(tokens[1])
                current_band.append([k, energy])
        if current_band:
            bands.append(np.array(current_band))
    return bands

def plot_combined_band(ax, fatbands, normalbands, cmap='Reds'):
    for idx, band in enumerate(fatbands):
        k = band[:, 0]
        energy = band[:, 1]
        weight = band[:, 2]
        sc = ax.scatter(k, energy, c=weight, s=weight * 100, cmap=cmap,
                        edgecolors='k', linewidths=0.5, alpha=0.5, zorder=2)

    for band in normalbands:
        k = band[:, 0]
        energy = band[:, 1]
        ax.plot(k, energy, color="blue", linewidth=1.0, zorder=1)

    ax.set_xlabel("K-path")
    ax.set_ylabel("Energy (eV)")
    ax.grid(True)
    return sc

def main():
    parser = argparse.ArgumentParser(description="Plot Fat Band + Normal Band from data files")
    parser.add_argument('--fatband', type=str, required=True, help="Fat band data filename (e.g. C_s.dat)")
    parser.add_argument('--band', type=str, required=True, help="Normal band data filename (e.g. BAND.dat)")
    parser.add_argument('--highlight', type=int, default=None, help="Band index to highlight (1-based index)")
    
    args = parser.parse_args()

    fatbands = parse_fatband_file(args.fatband)
    normalbands = parse_band_file(args.band)

    fig, ax = plt.subplots(figsize=(8, 6))
    sc = plot_combined_band(ax, fatbands, normalbands, highlight_band_index=args.highlight - 1 if args.highlight else None)
    fig.colorbar(sc, ax=ax, label="Orbital Weight")
    ax.set_title("Fat Band + Normal Band Structure")
    fig.tight_layout()
    fig.savefig(f"{args.fatband}_combined.png", dpi=300)

if __name__ == "__main__":
    main()