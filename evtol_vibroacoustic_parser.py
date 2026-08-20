import glob
import numpy as np
import matplotlib.pyplot as plt
 
PROBE_DIR = 'postProcessing/surfacePressureExtract'
PROBE_INDEX = 0          # which probe column to analyze
RHO_AIR = 1.225           # kg/m^3
P_REF = 20e-6              # Pa, standard acoustic reference pressure
TRANSIENT_CUTOFF = 0.02    # s, discard startup shock before this time
UNIFORM_DT = 1.0 / 20000.0  # s, resample grid (20 kHz)
FREQ_SEARCH_MIN = 10        # Hz, ignore near-DC content below this
FREQ_PLOT_MAX = 1000        # Hz, x-axis upper limit for the plot
 
 
def load_and_concatenate(probe_dir):
    folders = sorted(
        glob.glob(f'{probe_dir}/*/'),
        key=lambda x: float(x.split('/')[-2])
    )
    if not folders:
        raise FileNotFoundError(f"No segments found under {probe_dir}")
 
    all_data = []
    for folder in folders:
        fpath = folder + 'p'
        try:
            data = np.loadtxt(fpath, comments='#')
        except ValueError:
            with open(fpath) as f:
                lines = f.readlines()
            data = np.loadtxt(lines[:-1], comments='#')
        all_data.append(data)
        print(f"  {folder}: {data.shape[0]} rows, "
              f"t = {data[0,0]:.6f} to {data[-1,0]:.6f}")
 
    combined = np.vstack(all_data)
    _, unique_idx = np.unique(combined[:, 0], return_index=True)
    combined = combined[unique_idx]
    combined = combined[np.argsort(combined[:, 0])]
    return combined
 
 
def main():
    print("Initializing Post-Processing Engine...\n")
    print("Loading and concatenating time segments:")
    combined = load_and_concatenate(PROBE_DIR)
 
    t = combined[:, 0]
    p_kinematic = combined[:, 1 + PROBE_INDEX]
    p_physical = p_kinematic * RHO_AIR
 
    print(f"\nCombined dataset: {len(t)} rows, "
          f"t = {t[0]:.6f} to {t[-1]:.6f} s")
 
    mask = t > TRANSIENT_CUTOFF
    t_trim = t[mask]
    p_trim = p_physical[mask]
    print(f"Trimmed range (t > {TRANSIENT_CUTOFF}s): "
          f"{t_trim[0]:.6f} to {t_trim[-1]:.6f} s")
    print(f"Physical pressure range: {p_trim.min():.2f} to "
          f"{p_trim.max():.2f} Pa (std: {np.std(p_trim):.2f} Pa)")
 
    expected_q = 0.5 * RHO_AIR * 35**2
    print(f"Expected dynamic pressure: {expected_q:.1f} Pa "
          f"(sanity check -- pressure fluctuations should be a modest "
          f"fraction of this scale, not orders of magnitude larger)")
    
    t_uniform = np.arange(t_trim[0], t_trim[-1], UNIFORM_DT)
    p_uniform = np.interp(t_uniform, t_trim, p_trim)
    N = len(p_uniform)
    print(f"\nResampled to uniform {1/UNIFORM_DT:.0f} Hz grid: {N} samples")
 
    p_fluct = p_uniform - np.mean(p_uniform)
    window = np.hanning(N)
    p_windowed = p_fluct * window
    window_correction = N / np.sum(window)
 
    fft_result = np.fft.fft(p_windowed)
    freqs = np.fft.fftfreq(N, d=UNIFORM_DT)[:N // 2]
    amplitude_spectrum = (np.abs(fft_result) / N)[:N // 2] * window_correction
    amplitude_spectrum[1:] = 2.0 * amplitude_spectrum[1:]
 
    SPL_dB = 20 * np.log10(np.maximum(amplitude_spectrum, 1e-10) / P_REF)
 
    valid = freqs > FREQ_SEARCH_MIN
    peak_idx = np.argmax(SPL_dB[valid])
    peak_freq = freqs[valid][peak_idx]
    peak_SPL = SPL_dB[valid][peak_idx]
    freq_resolution = 1 / (N * UNIFORM_DT)
 
    spl_at_120 = SPL_dB[np.argmin(np.abs(freqs - 120))]
 
    print(f"\nFrequency resolution (df): {freq_resolution:.3f} Hz")
    print(f"Dominant peak: {peak_freq:.1f} Hz at {peak_SPL:.1f} dB")
    print(f"SPL at propeller BPF (120 Hz): {spl_at_120:.1f} dB")

    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['Helvetica', 'Arial', 'DejaVu Sans']
    fig, ax = plt.subplots(figsize=(10, 5.5), dpi=300)
    ax.semilogx(freqs, SPL_dB, color='#1A365D', linewidth=1.6)
    ax.axvline(x=peak_freq, color='#C53030', linestyle=':', linewidth=1.5, alpha=0.8)
    ax.scatter([peak_freq], [peak_SPL], color='#D69E2E', edgecolor='#1A365D',
               s=100, zorder=5)
    callout_text = f"Vortex Shedding Peak:\n{peak_SPL:.1f} dB at {peak_freq:.1f} Hz"
    ax.annotate(callout_text,
                xy=(peak_freq, peak_SPL),
                xytext=(peak_freq * 1.4, peak_SPL - 25),
                arrowprops=dict(arrowstyle="->", color='#2D3748',
                                 connectionstyle="arc3,rad=.15", linewidth=1.2),
                fontsize=11, fontweight='bold', color='#2D3748',
                bbox=dict(boxstyle="round,pad=0.5", facecolor='#F7FAFC',
                          edgecolor='#E2E8F0', lw=1))
    ax.set_title('Vibroacoustic Sound Spectrum (Corrected Model)',
                  fontsize=14, fontweight='bold', pad=15, color='#1A365D')
    ax.set_xlabel('Frequency (Hz)', fontsize=11, labelpad=8, fontweight='medium')
    ax.set_ylabel('Sound Pressure Level (dB rel 20 $\\mu$Pa)', fontsize=11,
                   labelpad=8, fontweight='medium')
    ax.set_xlim(FREQ_SEARCH_MIN, FREQ_PLOT_MAX)
    ax.set_ylim(0, peak_SPL + 25)
    ax.grid(True, which="both", linestyle="--", linewidth=0.8,
            color='#E2E8F0', alpha=0.7)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color('#718096')
    ax.spines['bottom'].set_color('#718096')
    plt.tight_layout()
 
    output_img = 'evtol_acoustic_spectrum_corrected.png'
    plt.savefig(output_img, dpi=300, bbox_inches='tight')
    print(f"\n[SUCCESS] Plot saved to disk as '{output_img}'")
 
 
if __name__ == '__main__':
    main()