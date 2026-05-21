## RatchetModel_Codes

This repository contains XPPAUT and MATLAB codes for reproducing the figures in the main text and supplementary material of the manuscript:

*“The Ratchet Model of Synovial Flares in Palindromic Rheumatism”*

---

## Figures

### **Fig 1 
Code for generating Figure 1 in the main text.

- Language: MATLAB / XPPAUT (as needed)
- Output: Fig 1A reproduces the original palindromic simulation. Fig 1B produces the conceptual model of disease progression, that we are aiming to achieve.

---

### **Fig 3 
Code for generating Figure 3 in the main text.

- Language: MATLAB / XPPAUT (as needed)
- Output: Produces the simulation figures for "flares" and "phase-space" plots as shown in Fig 3A, 3B and 3C.

---

### **Fig 4
Code for generating Figure 4 in the main text.

- Language: MATLAB
- Output: Produces three figures containing simulations of patient diary data
---

### **Fig 5 
Code for generating Figure 5 in the main text.

- Language: MATLAB and C
- Details:
    1. The file "lhs_50000BiFW.csv" contains parameter combinations that correspond to flare durations of <24h, 24-48h, 48-72h and >72h. The parameter sets in the file is used to create the         parallel-coordinates plot to visualise the matrix. The selected parameters are used to create the corresponding flares.
    2. The LHS folder contains the method to construct the parameter arrays, and divide them into no-saddle and saddle groups.    
         a. Run the LHS.m file to generate all the .csv's, with different lengths.    
         b. Run "gcc execute.c compute.c -lm -o execute" -- it will generate the execute.exe file.    
         c. Run ./execute -- it will ask you to prompt the file you want to scan (i.e. the LHS sets generated earlier in .csv), and the name of the file you want to generate (i.e. the saddle sets as .csv). Put both file names without " ".    
         d. Run the calculate_timewidth.m file to generate the final file with flare widths and parameters.

    The files inside LHS folder, namely, "lhs_500.csv", "lhs_1000.csv", "lhs_5000.csv", "lhs_10000.csv", "lhs_50000.csv" and "lhs_100000.csv" are created by running the lhs_matlab.m file. The file "lhs_100SD.csv" is created by running the C files, as mentioned earlier. Finally, the "lhs_100SDTW.csv" file is created by running the calculate_timewidth.m file. The files inside the mainfolder, i.e. "lhs_50000Bi.csv" and "lhs_50000BiFW.csv", are chosen for further analysis.
---

### **Fig 6   
Code for generating Figure 6 in the main text.

- Language: XPPAUT and MATLAB
- Details: Create files "a1rise.dat" and "a1rise2.dat" with a1_.ode. The other ".dat" files (namely a1high_bif.dat, a1highbif2.dat, a1high_2bif.dat and a1lowbif.dat) are produced for reproducing the bifurcation figures. Use Fig6.m to plot.

---

### **Fig 7  
Code for generating Figure 7 in the main text.

- Language: MATLAB
- Output: Produces the phase plot of $\alpha_1$.

---

### **Fig 8  
Code for generating Figure 8 in the main text.

- Language: XPPAUT/MATLAB
- Output: Produces the $p$ and corresponding $\alpha_4$ plots.

---

### **Fig 9  
Code for generating Figure 9 in the main text.

- Language: MATLAB
- Details: Figure 9A produces the nullcline figure for $\alpha_1$ and $f$. Figure 9B produces the nullcline figure for $\alpha_4$ and $f$.

---

### **Fig 10 
Code for generating Figure 10 in the main text.

- Language: XPPAUT and MATLAB
- Details: Create the 12 month trajectories in $p$, $\alpha_4$ and $f$ with f12monthsF.ode, which is saved in f12m.dat. Correspondingly, the 3 month trajectories and 15 day trajectories    are created using f3months.ode and f15days.ode, and saved in f3m.dat and f15d.dat. 

---

### **Fig 11  
Code for generating Figure 11 in the main text.

- Language: MATLAB
- Details: There are five files corresponding to inter flare intervals of 8 months, 6 months, 45 days, 30 days and 15 days (namely f8m.dat, f6m.dat, f3m.dat f45d.dat, f30d.dat and f15days.dat. Use Fig11a.m to visualise the average RMS decreasing curve. Use Fig11b.m to show the bifurcation in nullclines.

---

### **Supplementary Figures**
Code used for supplementary simulations and plots.

### **SM1
- Language: XPPAUT and MATLAB
- Details:
  1. Create the two_bifurcation.dat data file using the instructions in Bifurcation_a1a2.ode
  2. Create the twoParams_final.csv file, using twoParams_final.m. It generates the combinations of parameters of alpha1-alpha2 that creates "flares" that go back to baseline.
  3. Run the Analysis_twoParams.m to generate the phasespace.eps file.
### **SM2:
- Language: MATLAB  
- Details: Produces the relative-closeness plot for every parameter set, against the base parameter set (i.e. >72h)
### **SM3:
- Language: XPPAUT
- Details: Produces the "flares" using $\alpha_1$ stimulation; to mimic the same simulation using spike in $p$
### **SM4:
- Language: XPPAUT
- Details: Produces the bifurcation figure of the modified model (that includes $f$), of $p$ against $\alpha_2$
### **SM5:
- Language: XPPAUT and MATLAB
- Details:
  1. Create the "twoparamsa1f.dat" using bifurcation_a1f.ode file. The instructions are inside the file.
  2. Plot the figure using Supp_SM5.m
