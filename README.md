[README.md](https://github.com/user-attachments/files/36940049/README.md)
# Disease Transmission and Awareness Dynamics: MATLAB Code

This repository contains the MATLAB code for the manuscript: When Information Goes Viral: Linking Disease Transmission and Awareness Dynamics

The single script `awareness\\\_model.m` reproduces every numerical result in the manuscript. It simulates a six-compartment epidemic model in which awareness spreads through the media and from person to person.

## Requirements
* MATLAB R2018b or later (the script uses `yline`)
* No additional toolboxes or data files

## Quick start
1. Download `awareness\\\_model.m` and keep that file name.
2. In MATLAB, make the folder containing the file your current folder.
3. Run:
```matlab
   awareness\\\_model
   ```
Numerical results are printed in the Command Window, and six figures open.
* **The script clears your workspace.** It starts with `clear; close all; clc;`, so save any open work first.
* **Nothing is saved to disk.** To save a figure, use, for example, `exportgraphics(figure(4), 'figure4.pdf')` (R2020a or later) or `saveas(figure(4), 'figure4.png')`.
* **Section 5 is the slowest part.** It runs 961 simulations. For a quick test, use a coarser grid, such as `gg = 0:0.05:0.3; dd = 0:0.05:0.3;`. The `fprintf` at the end of Section 5 uses fixed grid positions, so comment it out or update its indices if you change the grid.

## What each section produces
|Section|Content|Output in the paper|
|-|-|-|
|1|Convergence test of the RK4 solver|Table 1, Figure 1|
|2|Eigenvalues at the disease-free equilibrium (DFE)|Check of Theorem 6|
|3|Scenario 1: five values of the media rate `gamma`|Table 3, Figures 2–3|
|4|Scenario 1: sweep over `gamma`|Figure 4|
|5|Scenario 2: map over `gamma` and `delta`|Figure 5|
|6|Scenario 3: endemic equilibria|Figure 6|

After one full run, you can run a single section by placing the cursor in it and pressing **Ctrl+Enter** (**Cmd+Enter** on a Mac).

## Model variables
The state vector is always ordered as

```
x = \\\[I\\\_a; I\\\_u; S\\\_a; S\\\_u; R\\\_a; R\\\_u]
```

where `I`, `S` and `R` are infected, susceptible and recovered individuals, and the subscripts `a` and `u` mean aware and unaware. Time is in days, and populations are fractions of the initial total population, `N(0) = 1`.

Except for the equilibrium calculations, simulations start with 1% unaware infected and 99% unaware susceptible individuals: `x0 = \\\[0; 0.01; 0; 0.99; 0; 0]`.

## Parameters
Baseline values are set in the function `awareness\\\_params`. All rates are per day.

|Code name|Meaning|Baseline|
|-|-|-|
|`beta1`|Transmission, aware susceptible and unaware infected|0.25|
|`beta2`|Transmission, aware susceptible and aware infected|0.10|
|`beta3`|Transmission, unaware susceptible and aware infected|0.30|
|`beta4`|Transmission, unaware susceptible and unaware infected|0.50|
|`alpha`|Recovery|0.10|
|`delta`|Person-to-person information sharing|0.10|
|`gamma`|Information from mass and social media|0.05|
|`eps`|Natural mortality|1/(70·365)|
|`mu`|Birth|equal to `eps`|
|`eps1`|Disease-induced mortality|0.005|

### Changing parameters

Pass name–value pairs; all other parameters keep their baseline values:

```matlab
p = awareness\\\_params('gamma', 0.10, 'delta', 0.02);
```

Two points need care:

* **Changing `eps` does not change `mu`.** To keep births and natural deaths balanced, set both: `awareness\\\_params('eps', 0.01, 'mu', 0.01)`.
* **Names are not checked.** A misspelled name, such as `'gama'`, gives no error, and the baseline value is used. Names are case-sensitive.

## Running your own simulation

The functions are local to the script, so they cannot be called from the Command Window or from another file. The simplest approach is to add a new section to `awareness\\\_model.m`, just above the `MATLAB FUNCTIONS` heading:

```matlab
%% My simulation
p  = awareness\\\_params('gamma', 0.05);
x0 = \\\[0; 0.01; 0; 0.99; 0; 0];
\\\[t, X] = rk4(@awareness\\\_rhs, \\\[0 200], x0, 0.1, p);
o  = awareness\\\_outputs(t, X, p);

fprintf('Peak %.4f on day %.1f, attack size %.4f\\\\n', o.peak, o.tpeak, o.cuminc);
figure; plot(t, o.I); xlabel('t (days)'); ylabel('Total infected');
```

This should print `Peak 0.1815 on day 17.4, attack size 0.5985`.

To use a function in other scripts, copy it into its own file named after the function (for example, `rk4.m`), together with any functions it calls.

## Main functions

|Function|Purpose|
|-|-|
|`awareness\\\_params`|Baseline parameters, with optional changes|
|`awareness\\\_rhs`|Right-hand side of the model equations|
|`rk4`|Fixed-step, fourth-order Runge–Kutta solver; each row of `X` is one time point|
|`awareness\\\_dfe`|Susceptible levels at the DFE|
|`awareness\\\_R0`|Reproduction number at given susceptible levels|
|`awareness\\\_jacobian`|Analytic Jacobian matrix|
|`awareness\\\_outputs`|Total infected, population, aware fraction, peak and its time, attack size, deaths|
|`awareness\\\_endemic`|Endemic equilibria: interior (`Estar`) and aware-only (`Ea`)|

The remaining functions (`endemic\\\_\\\*` and `scan\\\_roots`) are helpers for `awareness\\\_endemic`.

## Points to keep in mind

* **Disease-free equilibrium:** a nontrivial DFE exists only when `mu = eps`. Otherwise, `awareness\\\_dfe` gives a warning and its result should not be used.
* **Endemic equilibria:** these require `0 < mu - eps < eps\\\*eps1/(eps + alpha)`. Outside this range, `awareness\\\_endemic` returns empty arrays, and `info.message` gives the reason.
* **Two reproduction numbers:** `R0(DFE)` is evaluated at the disease-free equilibrium, and `R\\\_init` at the initial state. An outbreak can occur when `R0(DFE) < 1` if `R\\\_init > 1`, as happens at the baseline values.
* **The case `gamma = 0`:** there are two families of DFEs (see the paper). Section 3 therefore prints `NaN` for `R0(DFE)`, while Section 4 reports the value for the single DFE returned by `awareness\\\_dfe`.
* **Scenario 3 is illustrative:** its demographic rates are deliberately inflated to make the long-term behavior visible.
* **Step size:** the solver does not adjust its step or estimate its error. If you use much larger rates, repeat the run with half the step size `h` and confirm that the results do not change.

## Checking your results

A correct run should give these values, up to rounding:

|Section|Quantity|Expected value|
|-|-|-|
|1|Observed order of convergence|approaches 4 (last value 3.98)|
|2|`R0` at baseline|0.9525|
|3|Peak infected, `gamma = 0`|0.4643|
|3|Peak infected, `gamma = 0.05`|0.1815|
|4|Attack size, `gamma = 0` and `gamma = 0.3`|0.9820 and 0.1776|
|5|Attack size, `gamma = delta = 0.3`|0.1648|
|6|Prevalence `I/N` at `t = 4000`, both values of `delta`|0.0400|

## Citation, license and contact
* **Citation:** if you use this code, please cite the paper above.
* **Contact: Nicolae Tarfulea, ntarfule@purdue.edu** 

## Acknowledgment
The original MATLAB codes were written by the student authors. Claude (Anthropic) was used to consolidate and streamline them into this single script.
