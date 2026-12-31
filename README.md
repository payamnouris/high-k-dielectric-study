# High-k gate dielectrics: capacitance and electron tunnelling

A small numerical study inspired by Unit 6 (Tunneling) of the Nanoelectronics course at FAU Erlangen-Nürnberg (Dr. Michael Jank, 2024). This is an independent learning exercise revisiting the course material in December 2026, not an original course submission. The code and baseline results are provided as a learning scaffold for hands-on review, rerunning and interpretation.

## Question
Can a physically thicker dielectric retain the capacitance of a thin SiO2 film, and how does that change the ideal electron tunnelling barrier?

The model compares a 4 nm SiO2 reference, HfO2 at matched equivalent oxide thickness (EOT), the effect of an unintended 1 nm interfacial SiO2 film, and a redesigned bilayer. The course exercise specifies HfO2 relative permittivity 35 and conduction-band offsets 3.5 eV (SiO2) and 1.5 eV (HfO2). The standard SiO2 reference value 3.9 is taken from the BSIM4 manual. Actual film permittivities and offsets depend on material preparation and interfaces. The voltage is prescribed across the dielectric; the study is not an attempted self-consistent semiconductor simulation.

## Model

- Planar, one-dimensional, charge-free dielectric layers.
- Electrostatic capacitance per area: C/A = 1 / sum(d_i / epsilon_i).
- EOT = 3.9 × sum(d_i / k_i), with consistent length units.
- Field in layer i: F_i = V / [k_i × sum(d_j / k_j)].
- Electron energy reference: injecting electron at rest. The barrier in layer i is the assigned band offset minus the local electrostatic potential drop.
- Illustrative WKB transmission estimate: log10(T) = −2/(ln(10) hbar) × integral sqrt(2 m* max(U, 0)) dx. Energies and distances are converted to SI units. A common effective mass of 0.5 m_e is used solely to isolate the role of the barrier profile; it is not a measured material parameter.

## Results

| Structure | Physical thickness (nm) | EOT (nm) | C for 1 µm² (fF) |
| --- | ---: | ---: | ---: |
| SiO2 reference | 4.00 | 4.00 | 8.63 |
| HfO2, matched EOT | 35.90 | 4.00 | 8.63 |
| Same HfO2 + 1 nm SiO2 | 36.90 | 5.00 | 6.91 |
| Redesigned bilayer | 27.92 | 4.00 | 8.63 |

![Equivalent oxide thickness](figures/01_eot.png)

A high-k film can be much thicker than SiO2 for the same capacitance. A 1 nm interfacial SiO2 layer adds exactly 1 nm to the EOT in this ideal series model. It reduces capacitance by 20% if the HfO2 thickness remains unchanged. Reducing the HfO2 thickness to 26.92 nm restores the original EOT.

![Physical thickness and capacitance](figures/04_comparison.png)

![Ideal barrier profiles](figures/02_barrier_profiles.png)

At 1.6 V the SiO2 reference field is 0.4 V/nm. The matched HfO2 film has a smaller field, about 0.0446 V/nm, and a lower barrier. The positive part of the curve is the classically forbidden region. Profiles use different horizontal scales to show each film clearly.

![Illustrative WKB trend](figures/03_tunnelling_trend.png)

The WKB estimates vary strongly with thickness, band offset and applied voltage. The WKB calculation keeps only the leading exponential term and does not resolve interface reflection, prefactors or coherent interference. These values are **not leakage current densities or measured material properties**. A real device requires effective mass calibration, carrier distributions, interface transport, traps, image-force effects and semiconductor electrostatics. This is normal-electron tunnelling, not Cooper-pair tunnelling; the connection to other quantum-electronic devices is the transferable understanding of barrier physics and capacitance.

## Reproduce

Install the dependencies into a Python environment, then run:

```bash
pip install -r requirements.txt
python model.py
```

The script generates four figures in `figures/`, two CSV files in `results/`, and automatically checks the capacitance equivalence, 20% interface penalty, voltage sum, continuity of electric displacement, monotonic voltage trend and analytical integration of the WKB exponent versus numerical quadrature.

An independent quadrature-based check in `audit_results.py` reproduces all 604 voltage-sweep values with a maximum absolute difference below 10⁻⁹ in log10(T); this confirms implementation consistency, not experimental accuracy. Run it after model.py.

## Suggested own extension
1. Create an additional layer stack in a Python shell after importing model.py, using 0.5 nm interfacial SiO2. Calculate the HfO2 thickness needed for the same EOT without altering the baseline tests.
2. Change the illustrative effective mass from 0.5 to 0.3 times the free electron mass and explain what changes in the WKB plot (and what does not change in the capacitance plot).
3. Rerun the script, verify the checks, and describe the results in your own words.

## Source
Michael Jank, *Nanoelectronics 2024*, FAU Erlangen-Nürnberg, Unit 6: Tunneling, especially slides 14–15 and 19–20, and exercise A6 on alternative gate dielectrics. The original course slides and exercise PDF are not included.

- [UC Berkeley BSIM4 manual, Chapter 1 (effective oxide thickness)](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2000/Archive/ERL-00-48.pdf#page=9).
- [MIT OpenCourseWare, Quantum Physics III, Chapter 3 (semiclassical approximation and barrier tunnelling)](https://www.ocw.mit.edu/courses/8-06-quantum-physics-iii-spring-2018/bf207c35150e1f5d93ef05d4664f406d_MIT8_06S18ch3.pdf#page=19).
