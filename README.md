# MATI (Microstructural Analysis of Tissues by Imaging)

MATI v1.1.1 is a GPU-accelerated MATLAB toolbox for microstructural diffusion MRI simulation and data fitting with a user-friendly graphical user interface. MATI runs a Finite Difference simulation to simulate diffusion MRI signals arising from arbitrary modeled microstructural tissues and diffusion pulse sequences. As a general framework for data fitting, MATI fits any user-customized signal model to experimental data to extract parameters with a selection of fitting methods. The included microstructural models are IMPULSED, JOINT, EXCHANGE, VERDICT, and MRI-cytometry.

MATI was developed by Dr. Junzhong Xu at Vanderbilt University Medical Center. Please send your comments or questions to Junzhong (JZ) Xu (junzhong.xu@vanderbilt.edu).

# Get started

**Everything is on this page: the installer, the source code, and the examples with their data.** You do not need to download anything from the Releases page.

1. **Download.** Click the green **Code** button at the top of this page, choose **Download ZIP**, and unzip it. If you use git, run `git clone https://github.com/jzxu0622/mati.git` instead.
2. **Use the GUI.** In MATLAB, go to the **APPS** tab, click **Install App**, and choose `MATI.mlappinstall`. MATI then appears in your list of apps. See `MATI_Guide.pdf` for a walk-through with screenshots.
3. **Use scripts.** Add the unzipped folder (the one that contains `+mati`) to the MATLAB path, go to an example folder, and run the example. You do not need to install the app for this.

   ```matlab
   addpath('C:\path\to\mati')      % the folder that contains +mati
   cd('C:\path\to\mati\Examples\Eg02_IMPULSED')
   Eg02_IMPULSED
   ```

# Requirements

- MATLAB R2024b is recommended. MATI v1.1.1 was tested on Windows with R2024b and R2025b. The GUI may not display correctly in some other versions.
- MATLAB toolboxes: Optimization, Global Optimization, Statistics and Machine Learning, Image Processing, and Parallel Computing.
- A supported GPU is optional. If you do not have one, set the `useGPU` option to `'n'`.

# What is in this repository

| File or folder | Description |
| --- | --- |
| `MATI.mlappinstall` | Installer for the MATI app (GUI) |
| `MATI_Guide.pdf` | Quick guide to simulation and data fitting with the GUI |
| `Examples/` | Example scripts and sample data; see [Examples/README.md](Examples/README.md) |
| `+mati/` | Source code of the MATI package |
| `matiGUI.mlapp` | Source of the GUI |
| `LICENSE.md` | License |

# What is new in v1.1.1

- The acquired signals and the model signals are now normalized in the same way before fitting. In v1.1, S(b=0) was extrapolated from b>0 for the acquired signals only, which biased the fitted parameters; for example, v_in was too high. **Fitted values therefore differ from v1.1.** This affects IMPULSED, JOINT, EXCHANGE, and VERDICT.
- If "Remove IVIM" is "no" (`fitopts.flag.deivim = 'n'`), signals are divided by the measured b=0 signal of each diffusion time. If it is "yes" (`'y'`), S(b=0) is extrapolated for both the acquired signals and the model signals.
- "Remove IVIM" is now "no" by default for IMPULSED and EXCHANGE in scripts, as it already was for JOINT and the GUI.
- To reproduce v1.1 results, set `fitopts.flag.normalization = 'v1.1'` and set `fitopts.flag.deivim` to the value used with v1.1.

# What is new in v1.1

- The full source code and all examples are now on the main page.
- The EXCHANGE models are included in the package and the GUI, with an example (Eg08).
- The GUI now fits VERDICT, shows a message for options that are not included yet, uses edited tissue parameters and T2 in simulations, and follows the GPU setting.
- IMPULSED, JOINT, and EXCHANGE now share the same default dictionary (parameter ranges and steps) and prior distribution, so fitted values can differ slightly from v1.0.
- Polynomial regression, Bayesian fitting without a GPU, and SIR-qMT fitting were fixed.

# References

If you use MATI, either in whole or in part, please cite

1. this source code: https://github.com/jzxu0622/mati
2. the MATI paper: https://arxiv.org/abs/2411.04401
