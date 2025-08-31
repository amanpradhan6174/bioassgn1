# bioassgn1.py
# Hardy-Weinberg Equilibrium for 3-allele 1-locus system
# Aman Pradhan, Roll No: 2311020

import numpy as np
import matplotlib.pyplot as plt


# Part 1: Show genotype frequencies remain constant under HW equilibrium

# Example gene frequencies
p = 0.3
q = 0.4
r = 1 - (p + q)   # ensure p + q + r = 1

# Check validity
if p < 0 or q < 0 or r < 0:
    raise ValueError("Invalid: p + q must be <= 1, so that r >= 0")

# Genotype frequencies under HW equilibrium
A1A1 = p**2
A2A2 = q**2
A3A3 = r**2
A1A2 = 2 * p * q
A1A3 = 2 * p * r
A2A3 = 2 * q * r
total = A1A1 + A2A2 + A3A3 + A1A2 + A1A3 + A2A3

# Save results to text file
with open("output.txt", "w") as f:
    f.write("Hardy-Weinberg Equilibrium for 3-allele system\n")
    f.write(f"p = {p:.3f}, q = {q:.3f}, r = {r:.3f}\n\n")
    f.write("Genotype frequencies:\n")
    f.write(f"A1A1 = p^2 = {A1A1:.3f}\n")
    f.write(f"A2A2 = q^2 = {A2A2:.3f}\n")
    f.write(f"A3A3 = r^2 = {A3A3:.3f}\n")
    f.write(f"A1A2 = 2pq = {A1A2:.3f}\n")
    f.write(f"A1A3 = 2pr = {A1A3:.3f}\n")
    f.write(f"A2A3 = 2qr = {A2A3:.3f}\n")
    f.write(f"Sum = {total:.3f}\n\n")
    f.write("-> The sum is 1, so frequencies remain constant under HW equilibrium.\n")


# Part 2: Show variation with p, q, r

# Case 1: Fix q, vary p
q_fixed = 0.3
p_values = np.linspace(0, 1 - q_fixed, 200)
r_values = 1 - (p_values + q_fixed)

A1A1 = p_values**2
A2A2 = q_fixed**2
A3A3 = r_values**2
A1A2 = 2 * p_values * q_fixed
A1A3 = 2 * p_values * r_values
A2A3 = 2 * q_fixed * r_values

plt.figure()
plt.plot(p_values, A1A1, label="A1A1 = p^2")
plt.plot(p_values, [A2A2]*len(p_values), label="A2A2 = q^2 (const)")
plt.plot(p_values, A3A3, label="A3A3 = r^2")
plt.plot(p_values, A1A2, label="A1A2 = 2pq")
plt.plot(p_values, A1A3, label="A1A3 = 2pr")
plt.plot(p_values, A2A3, label="A2A3 = 2qr")
plt.xlabel("p")
plt.ylabel("Genotype frequency")
plt.title("Fix q, vary p (r adjusts)")
plt.legend()
plt.savefig("fig1_qfix.png")

# Case 2: Fix p, vary q
p_fixed = 0.3
q_values = np.linspace(0, 1 - p_fixed, 200)
r_values = 1 - (p_fixed + q_values)

A1A1 = p_fixed**2
A2A2 = q_values**2
A3A3 = r_values**2
A1A2 = 2 * p_fixed * q_values
A1A3 = 2 * p_fixed * r_values
A2A3 = 2 * q_values * r_values

plt.figure()
plt.plot(q_values, [A1A1]*len(q_values), label="A1A1 = p^2 (const)")
plt.plot(q_values, A2A2, label="A2A2 = q^2")
plt.plot(q_values, A3A3, label="A3A3 = r^2")
plt.plot(q_values, A1A2, label="A1A2 = 2pq")
plt.plot(q_values, A1A3, label="A1A3 = 2pr")
plt.plot(q_values, A2A3, label="A2A3 = 2qr")
plt.xlabel("q")
plt.ylabel("Genotype frequency")
plt.title("Fix p, vary q (r adjusts)")
plt.legend()
plt.savefig("fig2_pfix.png")

# Case 3: Fix r, vary p
r_fixed = 0.2
p_values = np.linspace(0, 1 - r_fixed, 200)
q_values = 1 - (p_values + r_fixed)

A1A1 = p_values**2
A2A2 = q_values**2
A3A3 = r_fixed**2
A1A2 = 2 * p_values * q_values
A1A3 = 2 * p_values * r_fixed
A2A3 = 2 * q_values * r_fixed

plt.figure()
plt.plot(p_values, A1A1, label="A1A1 = p^2")
plt.plot(p_values, A2A2, label="A2A2 = q^2")
plt.plot(p_values, [A3A3]*len(p_values), label="A3A3 = r^2 (const)")
plt.plot(p_values, A1A2, label="A1A2 = 2pq")
plt.plot(p_values, A1A3, label="A1A3 = 2pr")
plt.plot(p_values, A2A3, label="A2A3 = 2qr")
plt.xlabel("p")
plt.ylabel("Genotype frequency")
plt.title("Fix r, vary p (q adjusts)")
plt.legend()
plt.savefig("fig3_rfix.png")

print("Output saved in 'output.txt'")
print("Plots saved as fig1_qfix.png, fig2_pfix.png, fig3_rfix.png")
