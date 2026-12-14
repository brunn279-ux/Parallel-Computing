import numpy as np
import matplotlib.pyplot as plt

def Tp(N, p):

   return np.sqrt(p)*((N/np.sqrt(p))**3+2*(1+N*N/p))

def Ts(N):

    return N*N*N

p = np.linspace(1, 16, num=8)
p = p**2

N = np.linspace(1, 4096, num=4096)

eff = np.zeros((p.size))


for lv1 in range(1, 12):

    dum = 2**lv1

    eff = Ts(N[dum-1])/p/Tp(N[dum-1], p)

    fig, ax = plt.subplots()
    ax.set_xlabel('procs')
    ax.set_ylabel('efficiency')
    ax.set_title(f'N = {int(N[dum-1]):d}')
    ax.plot(p, eff)
    ax.grid(True)
    plt.savefig(f'eff_N{int(N[dum-1]):d}.pdf')
