import numpy as np
import matplotlib.pyplot as plt


def shooting_method(e,
                    ximax: float=8,ximin: float=-8, nu0: float=6.0, Nsteps: int=1600):
    """
    Given an eigenenergy guess, find the numerical approximation of the eigenstate.
    Energy guess must satisfy the condition -nu0 < e < 0.
    """
    if ximax <= ximin:
        raise ValueError(f"Unvalid spatial interval:[{ximin},{ximax}]")

    if nu0 <= 0:
        raise ValueError(f" Energy depth must be defined positive")

    if e >= 0 or e <= -nu0:
        raise ValueError(f"Energy guess does not satisfy the condition -nu0 < e < 0")

    #Total energy
    f = lambda x: -e - nu0/(np.cosh(x))**2 

    #Parameters
    xi = np.linspace(ximin,ximax,Nsteps)
    h = (ximax-ximin)/(Nsteps-1)
    print(f"h:{h}")

    phi = np.zeros(Nsteps)
    phi[0] = 1
    phi[1] = np.exp(h*np.sqrt(-e))

    for i in range(2,Nsteps):
        phi[i] = (2 + (h**2)*f(xi[i-1]))*phi[i-1] - phi[i-2]

    return xi,phi