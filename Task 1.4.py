import numpy as np
import matplotlib.pyplot as plt

#Parameters
ximax = 8
ximin = -ximax
Nsteps = 100 * 2 * ximax
nuO = 6.0
epsilon = np.linspace(ximin, ximax, Nsteps + 1)
phi_vector = np.zeros(Nsteps + 1)

h = (ximax - ximin)/Nsteps
v_initial = 6.0
v_epsilon = -v_initial * np.cosh(epsilon)**-2
energy_guess = -4.001
q = np.sqrt(-energy_guess)
b = 2.0

phi_vector[0] = 1
phi_vector[1] = np.exp(q * h)
f_epsilon = v_epsilon - energy_guess

#ϕ[i + 1] ≈(2 + h2f [i])ϕ[i] − ϕ[i − 1]

for i in range(1, Nsteps): 
    phi_vector[i + 1] = (2 + h**2 * f_epsilon[i]) * phi_vector[i] - phi_vector[i-1]

plt.plot(epsilon, phi_vector)
plt.title(f'Wave Function With Energy Guess of {energy_guess}')
plt.xlabel("Epsilon Values")
plt.ylabel("Phi Values")
plt.show()
