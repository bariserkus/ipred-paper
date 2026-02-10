import sys
from pathlib import Path
#import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rc as rc

# g
g = 980.6; # cm/sec^2

#EQ IDs & Sensors
eq_id = ["20230206011732", "20230206102447"];

sensor = ["3112", "3116", "3115"];
#station =["St. A", "St. B", "St. C"]; # Legend for plots

data_spec = "mp_ResSpecAcc";

eq_to_plot = 0;


#Plotting Parameters
rc('text', usetex=True);
font = {'family':'Times', 'size': 14};
rc('font', **font);
    
lw = 2 #line width
    
xlim_min = 0;
xlim_max = 5;
ylim_min = 0;
ylim_max_hor = 1.0;
ylim_max_ver = 1.2;

line_style =["solid", "dashed", "dashdot" ]
    
fig1, ax1 = plt.subplots()
fig2, ax2 = plt.subplots()


for si, sname in enumerate(sensor):
    file_base = eq_id[eq_to_plot] + "_" + sname + "_" + data_spec + "_";
    file_E = file_base + "E.asc";
    file_N = file_base + "N.asc";
    file_U = file_base + "U.asc";

    #Check if the file exist
    path_file = Path("./" + file_E);
    if not path_file.exists():
        print(file_base + "Does not exist. Skipping...");
        continue;    

    # import horizontal acceleration response spectra
    rs_east = np.loadtxt(file_E, skiprows=64);
    T_east = rs_east[:,0];
    Sa_east = np.divide(rs_east[:,1],g);
    nsa_east = rs_east.shape[0];

    rs_north = np.loadtxt(file_N, skiprows=64);
    T_north = rs_north[:,0];
    Sa_north = np.divide(rs_north[:,1],g);
    nsa_north = rs_north.shape[0];

    rs_up = np.loadtxt(file_U, skiprows=64);
    T_up = rs_north[:,0];
    Sa_up = np.divide(rs_north[:,1],g);
    nsa_up = rs_north.shape[0];

  
    if nsa_east != nsa_north:
        print("Dimensions do not match")
        sys.exit(0);
        
    # Geometric Mean
    Sa_GM = np.sqrt(np.multiply(Sa_east, Sa_north));
    
    ax1.plot(T_east,Sa_GM, linewidth=lw, linestyle=line_style[si]);
    ax2.plot(T_up,Sa_up, linewidth=lw, linestyle=line_style[si]);
    
    
#ax1.plot(T_east,Sa_east, linewidth=lw);
#ax1.plot(T_north,Sa_north, linewidth=lw);
ax1.set_title("Horizontal Component (Geometric Mean)")
ax1.set_xlabel("Period, $T$ (sec)")
ax1.set_ylabel("Spectral Acceleration, $S_\mathrm{a}(T)$ (g)")
ax1.grid(True)
axes1 = fig1.gca()
axes1.set_xlim([xlim_min,xlim_max])
axes1.set_ylim([ylim_min,ylim_max_hor])
axes1.legend(sensor, loc='upper right')
#axes1.set_ylim([ymin,ymax])
fig1.savefig("..\\figures\\sa_hor_" + str(eq_to_plot) + ".pdf",
             bbox_inches='tight', pad_inches=0)

#ax2.plot(T_east,Sa_east, linewidth=lw);
#ax2.plot(T_north,Sa_north, linewidth=lw);
ax2.set_title("Vertical Component")
ax2.set_xlabel("Period, $T$ (sec)")
ax2.set_ylabel("Spectral Acceleration, $S_\mathrm{a}(T)$ (g)")
ax2.grid(True)
axes2 = fig2.gca()
axes2.set_xlim([xlim_min,xlim_max])
axes2.set_ylim([ylim_min,ylim_max_ver])
axes2.legend(sensor, loc='upper right')
#axes2.set_ylim([ymin,ymax])
fig2.savefig("..\\figures\\sa_ver_" + str(eq_to_plot) + ".pdf",
             bbox_inches='tight', pad_inches=0)
