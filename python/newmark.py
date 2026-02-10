import math
#import os
#import sys

import numpy as np
#import matplotlib
#matplotlib.rcParams['text.usetex'] = True
#matplotlib.rcParams['text.latex.unicode'] = True
import matplotlib.pyplot as plt
from matplotlib import rc as rc
#from newmark_function import newmark
from scipy.integrate import odeint


#ag_txt = np.loadtxt('eq_data.txt', skiprows=6,);  # the units are in g
ag_txt = np.loadtxt('180_FN.acc', skiprows=4);  # the units are in g
ags = ag_txt.flatten('C');
np.savetxt('ground_acc.txt', ags, fmt='%15.10f', delimiter='  ', newline='\n')
nag = len(ags);

start_t = 0;
dt = 0.005; #sec
end_t = (nag-1)*dt;
#t = np.arange(start_t,end_t, dt);  #dont use arange when dt is not an integer
t = np.linspace(start_t,end_t,nag);

pi = math.pi;

m = 1; # tons
T = 1; # sec
f = 1/T;  # Hz
w = 2*pi*f; # rad/sec
k = m*w**2; # kN/m
#k = 1000 # kN/m
eps = 0.05;  # damping ratio
c= 2*eps*w*m;  # kN.sec/m

p_exc = -m*ags*9.806;

beta = 1/4;
gamma = 1/2;

A = gamma/(beta*dt)*c + 1/(beta*dt**2)*m + k;
const1 = 1/(beta*dt)*m + gamma/beta*c;
const2 = 1/(2*beta)*m + dt*(gamma/(2*beta)-1)*c;
    
x = np.zeros((nag));
v = np.zeros((nag));
a = np.zeros((nag));

x0 = 1;
v0 = 0;

x[0] = x0;
v[0] = v0;
a[0] = (p_exc[0] - k*x0 - c*v0)/m;


ii = np.arange(1,nag);

for i in ii:
    ag_prev = ags[i-1];
    ag_next = ags[i];
    
    P_prev = -m*ag_prev*9.806;
    P_next = -m*ag_next*9.806;
    
    delta_P = P_next-P_prev;
    delta_P_tilde = delta_P + const1*v[i-1] + const2*a[i-1];
    
    delta_x = delta_P_tilde/A;
    delta_v = (gamma/(beta*dt))*delta_x - gamma/beta*v[i-1] + dt*(1-gamma/(2*beta))*a[i-1];
    delta_a = 1/(beta*dt**2)*delta_x - 1/(beta*dt)*v[i-1] - 1/(2*beta)*a[i-1];
    
    x[i] = x[i-1] + delta_x;
    v[i] = v[i-1] + delta_v;
    a[i] = a[i-1] + delta_a;


#Pythons ODE solver
def dy_dx(yy, tt):
    p_val = np.interp(tt, t, p_exc)
    return [yy[1], 1/m*(p_val -c*yy[1] - k*yy[0])];

y0 = [x0, v0];
YS = odeint(dy_dx, y0, t);
x_ode = YS[:,0];


#Difference between analytical solution and Newmark method
x_diff = x_ode - x;
#x_err = 100*np.divide(x_ode, x_sin, out=np.zeros_like(x_ode), where=x_sin!=0);
x_err = 100*np.divide(x_diff, np.max(np.abs(x_ode)));

#Plotting
rc('text', usetex=True)
font = {'family':'DejaVu Sans', 'size': 11}
rc('font', **font)

lw = 0.5 #line width

#xlim_max = end_t;
xlim_min = 5;
xlim_max = 15;


fig1, ax1 = plt.subplots()
ax1.plot(t,x_ode, linewidth=lw);
ax1.plot(t,x, linewidth=lw);
ax1.set_title("Yerdeğiştirme")
ax1.set_xlabel("$t$ (sn)")
ax1.set_ylabel("$x(t)$ (m)")
ax1.grid(True)
axes1 = plt.gca()
axes1.set_xlim([xlim_min,xlim_max])
plt.legend(['odeint(Python)', 'Newmark'], loc='upper right')
#axes1.set_ylim([ymin,ymax])
fig1.savefig("..\\paper\\figures\\eq\\displ.pdf", bbox_inches='tight')


fig2, ax2 = plt.subplots()
ax2.plot(t,v, linewidth=lw);
ax2.set_title("Hız")
ax2.set_xlabel("$t$ (sn)")
ax2.set_ylabel("$\dot{x}(t)$ (m/s)")
ax2.grid(True)
axes2 = plt.gca()
axes2.set_xlim([xlim_min,xlim_max])
#axes1.set_ylim([ymin,ymax])
fig2.savefig("..\\paper\\figures\\eq\\veloc.pdf", bbox_inches='tight')


fig3, ax3 = plt.subplots()
plt.plot(t,a, linewidth=lw);
ax3.set_title("İvme")
ax3.set_xlabel("$t$ (sn)")
ax3.set_ylabel("$\ddot{x}(t)$ ($\mathrm{m/s}^2$)")
ax3.grid(True)
axes3 = plt.gca()
axes3.set_xlim([xlim_min,xlim_max])
#axes1.set_ylim([ymin,ymax])
fig3.savefig("..\\paper\\figures\\eq\\accel.pdf", bbox_inches='tight')


fig4, ax4 = plt.subplots()
plt.plot(t,ags*9.806, linewidth=lw);
ax4.set_title("Yer İvmesi")
ax4.set_xlabel("$t$ (sn)")
ax4.set_ylabel("$\ddot{x}_\mathrm{g}(t)$ ($\mathrm{m/s}^2$)")
ax4.grid(True)
axes4 = plt.gca()
axes4.set_xlim([xlim_min,xlim_max])
#axes1.set_ylim([ymin,ymax])
fig4.savefig("..\\paper\\figures\\eq\\gracc.pdf", bbox_inches='tight')


fig5, ax5 = plt.subplots()
ax5.plot(t,x_diff, linewidth=lw);
ax5.ticklabel_format(axis='y', style='sci', scilimits=(0,0));
ax5.set_title('Yerdeğiştirme - Fark')
ax5.set_xlabel('$t$ (sn)')
ax5.set_ylabel(r'Fark $(m)$')
ax5.grid(True)
axes5 = plt.gca()
axes5.set_xlim([xlim_min,xlim_max])
#axes1.set_ylim([ymin,ymax])
fig5.savefig("..\\paper\\figures\\eq\\displ-diff.pdf", bbox_inches='tight')

fig6, ax6 = plt.subplots()
ax6.plot(t,x_err, linewidth=lw);
ax6.set_title(r'Normalize Fark, $\displaystyle \frac{\mathrm{Fark}}{\max (x_\mathrm{Analitik})} $')
ax6.set_xlabel('$t$ (sn)')
ax6.set_ylabel(r'N. Fark (\%)')
ax6.grid(True)
axes6 = plt.gca()
axes6.set_xlim([xlim_min,xlim_max])
#plt.legend(['AA'], loc='upper right')
#axes1.set_ylim([ymin,ymax])
fig6.savefig("..\\paper\\figures\\eq\\displ-err.pdf", bbox_inches='tight')