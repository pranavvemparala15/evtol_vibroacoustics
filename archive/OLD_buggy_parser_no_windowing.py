import os
import numpy as np
import matplotlib.pyplot as plt

print("Initializing Post-Processing Engine...\n")
openfoam_data_path = 'postProcessing/surfacePressureExtract/0/p'

if not os.path.exists(openfoam_data_path):
    print(f"Error: Missing raw data file at {openfoam_data_path}")
    exit(1)

try:
    raw_data = np.loadtxt(openfoam_data_path, comments='#')
    print(f"--> Success: Loaded {len(raw_data)} data rows directly from OpenFOAM.")
except Exception as e:
    print(f"Error reading file: {e}")
    exit(1)

t = raw_data[:, 0]               
p_kinematic = raw_data[:, 1]     

rho_air = 1.225                  
p_physical = p_kinematic * rho_air

# Strip out time-invariant mean aerodynamic pressure
p_fluctuating = p_physical - np.mean(p_physical)
N = len(t)
dt = t[1] - t[0]
Fs = 1.0 / dt                    

raw_data = np.loadtxt('postProcessing/surfacePressureExtract/0/p', comments='#')
t = raw_data[:, 0]
p_kinematic = raw_data[:, 1:]  # all probe columns
rho_air = 1.225
p_physical = p_kinematic * rho_air
print("Raw p_kinematic range:", p_kinematic.min(), p_kinematic.max())
print("Raw p_physical range (Pa):", p_physical.min(), p_physical.max())
print("Expected dynamic pressure (Pa):", 0.5*rho_air*35**2)
# FFT mapping
fft_result = np.fft.fft(p_fluctuating)
frequencies = np.fft.fftfreq(N, d=dt)[:N//2]
amplitude_spectrum = (np.abs(fft_result) / N)[:N//2]
amplitude_spectrum[1:] = 2.0 * amplitude_spectrum[1:] 

# Convert to Sound Pressure Level (dB relative to 20e-6 Pa)
p_ref = 20e-6                    
SPL_dB = 20 * np.log10(np.maximum(amplitude_spectrum, 1e-10) / p_ref)

# Find peak
max_idx = np.argmax(SPL_dB)
max_val = SPL_dB[max_idx]
peak_freq = frequencies[max_idx]

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Helvetica', 'Arial', 'DejaVu Sans']
fig, ax = plt.subplots(figsize=(10, 5.5), dpi=300)
ax.semilogx(frequencies, SPL_dB, color='#1A365D', linewidth=1.6, label='Acoustic Wave Distribution')
ax.axvline(x=peak_freq, color='#C53030', linestyle=':', linewidth=1.5, alpha=0.8)
ax.scatter([peak_freq], [max_val], color='#D69E2E', edgecolor='#1A365D', s=100, zorder=5)
callout_text = f"Propeller BPF Peak:\n{max_val:.2f} dB at {peak_freq:.1f} Hz"
ax.annotate(callout_text, 
            xy=(peak_freq, max_val), 
            xytext=(peak_freq * 1.4, max_val - 25),
            arrowprops=dict(arrowstyle="->", color='#2D3748', connectionstyle="arc3,rad=.15", linewidth=1.2),
            fontsize=11, fontweight='bold', color='#2D3748',
            bbox=dict(boxstyle="round,pad=0.5", facecolor='#F7FAFC', edgecolor='#E2E8F0', lw=1))
ax.set_title('Vibroacoustic Sound Spectrum', fontsize=14, fontweight='bold', pad=15, color='#1A365D')
ax.set_xlabel('Frequency (Hz)', fontsize=11, labelpad=8, fontweight='medium')
ax.set_ylabel('Sound Pressure Level (dB rel 20 $\mu$Pa)', fontsize=11, labelpad=8, fontweight='medium')
ax.set_xlim(10, 500) 
ax.set_ylim(0, max_val + 25)
ax.grid(True, which="both", linestyle="--", linewidth=0.8, color='#E2E8F0', alpha=0.7)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_color('#718096')
ax.spines['bottom'].set_color('#718096')
plt.tight_layout()
output_img = 'evtol_acoustic_spectrum.png'
plt.savefig(output_img, dpi=300, bbox_inches='tight')
print(f"\n[SUCCESS] Plot saved to disk as '{output_img}'\n")
