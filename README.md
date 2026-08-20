#### Aeroacoustic \& Vibroacoustic Analysis of an OTW eVTOL Configuration



An OpenFOAM and Python framework to evaluate surface pressure fluctuations, fluid-structure acoustic loading, and vibroacoustic excitation on Over-the-Wing (OTW) urban air mobility (UAM) aircraft configurations.



**Vibroacoustic Sound Spectrum:**

![Vibroacoustic Sound Spectrum](evtol_acoustic_spectrum_corrected.png)



**Features:**

* 2D transient incompressible CFD modeling via OpenFOAM (`pimpleFoam`)
* PIMPLE algorithm with adaptive time-stepping and Courant-Friedrichs-Lewy (CFL) stability enforcement (Co_max = 0.6)
* Wing geometry (NACA 0012, chord = 0.3 m) resolved as an explicit wall boundary patch via `snappyHexMesh`, with 5-layer boundary refinement
* Acoustic Sound Pressure Level (SPL) spectrum generation with automated peak detection
* Dominant spectral peak at **205.2 Hz, 91.8 dB** which is consistent with trailing-edge vortex shedding (Strouhal prediction ≈ 194 Hz)


**Folder Structure:**
```
evtol_vibroacoustics/
│
├── 0/                                      # Initial condition field data
├── constant/                               # Mesh topology and transport properties
├── system/                                 # blockMeshDict, snappyHexMeshDict, controlDict, fvSchemes, fvSolution
├── postProcessing/                         # Extracted OpenFOAM surface probe pressure data
├── archive/                                # Files from the pre-correction case 
│
├── evtol_acoustic_spectrum_corrected.png   # Frequency-domain SPL spectrum plot
├── evtol_vibroacoustic_parser.py           # Signal processing and spectral analysis script
├── make_wing.py                            # NACA 0012 airfoil STL geometry generator
├── log_final.pimpleFoam                    # Solver log
│
├── Project_Poster.pdf                      
├── README.md
├── requirements.txt
└── LICENSE
```


**Installation:**

```
pip install -r requirements.txt
```

**Running:**

```
python evtol_vibroacoustic_parser.py
```


**Future Improvements:**

* Validate vortex-shedding mechanism against Strouhal scaling across multiple flow speeds and wing thicknesses
* Coupled finite element shell solver for real-time panel deflection under corrected fluid loads
* 3D transient wake simulation using dynamic mesh rotor rotation