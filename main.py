# Task 1

import numpy as np
import random as rng
# Boltzmann constant
kB = 1.0


def thermal_reflection(n, T):
    """
    Generate a reflected velocity according to the
    flux-weighted Maxwellian distribution.

    Parameters
    ----------
    n : array-like
        Inward-pointing unit surface normal vector.
    T : float
        Temperature of the wall.

    Returns
    -------
    v_reflected : numpy array
        Random reflected velocity vector.
    """

    # Convert the normal vector into a NumPy array
    n = np.asarray(n, dtype=float)

    # Check that the normal vector is a non-zero vector
    norm_n = np.linalg.norm(n)
    if norm_n == 0:
        raise ValueError("The normal vector cannot be zero.")

    # Normalize the surface normal
    n = n / norm_n

    # Check that temperature is positive
    if T <= 0:
        raise ValueError("Temperature must be positive.")

    # Generate the normal velocity component
    # It follows a Rayleigh distribution
    vn = np.random.rayleigh(scale=np.sqrt(kB * T))

    # Generate the tangential velocity component
    # It follows a Gaussian distribution
    vt = np.random.normal(loc=0, scale=np.sqrt(kB * T))

    # Construct a unit tangential vector perpendicular to n
    t = np.array([-n[1], n[0]])

    # Combine normal and tangential components
    v_reflected = vn * n + vt * t

    return v_reflected


def specular_reflection(v, n):
    """
    Calculate the velocity after a specular reflection.

    Parameters
    ----------
    v : array-like
        Incoming velocity vector.
    n : array-like
        Unit surface normal vector.

    Returns
    -------
    v_reflected : numpy array
        Reflected velocity vector.
    """

    # Convert inputs into NumPy arrays
    v = np.asarray(v, dtype=float)
    n = np.asarray(n, dtype=float)

    # Normalize the surface normal
    norm_n = np.linalg.norm(n)
    if norm_n == 0:
        raise ValueError("The normal vector cannot be zero.")

    n = n / norm_n

    # Apply the specular reflection formula
    v_reflected = v - 2 * np.dot(v, n) * n

    return v_reflected

"""
Test 1:

# Test parameters
T = 1.0
N = 1_000_000

# Choose an arbitrary surface normal
n = np.array([1.0, 0.0])

# Generate N reflected velocities
velocities = np.array([
    thermal_reflection(n, T)
    for _ in range(N)
])

# Calculate the speed of every particle
speeds = np.linalg.norm(velocities, axis=1)

# Calculate the mean speed
mean_speed = np.mean(speeds)

# Calculate the mean squared speed
mean_squared_speed = np.mean(speeds**2)

# Theoretical predictions
theoretical_mean_speed = np.sqrt(8 * kB * T / np.pi)
theoretical_mean_squared_speed = 3 * kB * T

# Print the results
print("THERMAL REFLECTION TEST")
print("-----------------------")

print("Mean speed:")
print("Simulation:", mean_speed)
print("Theory:    ", theoretical_mean_speed)

print("\nMean squared speed:")
print("Simulation:", mean_squared_speed)
print("Theory:    ", theoretical_mean_squared_speed)
"""

"""
Test 2:

# Incoming velocity
v = np.array([3.0, -2.0])

# Surface normal (unit vector)
n = np.array([0.0, 1.0])

# Perform specular reflection
v_reflected = specular_reflection(v, n)

# Calculate speeds before and after collision
speed_before = np.linalg.norm(v)
speed_after = np.linalg.norm(v_reflected)

print("SPECULAR REFLECTION TEST")
print("------------------------")

print("Incoming velocity: ", v)
print("Reflected velocity:", v_reflected)

print("\nSpeed before:", speed_before)
print("Speed after: ", speed_after)
"""

"""
Test 3:

# Define an arbitrary surface normal
n = np.array([1.0, 1.0])
n = n / np.linalg.norm(n)

# Generate one thermal velocity
v = thermal_reflection(n, T=1.0)

# Calculate normal and tangential components
vn = np.dot(v, n)

t = np.array([-n[1], n[0]])
vt = np.dot(v, t)

print("GENERAL ORIENTATION TEST")
print("------------------------")

print("Surface normal:", n)
print("Generated velocity:", v)

print("Normal component:", vn)
print("Tangential component:", vt)

# Check that the particle moves away from the wall
assert vn > 0

print("\nTest passed: normal velocity is positive!")
"""



# Task 2
#Berechnung der Geschwindigkeit nur nach der Kollision
A = []
for i in range(0, 10000):
    # Generate the normal velocity component
    # It follows a Rayleigh distribution
    vn = np.random.rayleigh(scale=np.sqrt(kB * 1))

    # Generate the tangential velocity component
    # It follows a Gaussian distribution
    vt = np.random.normal(loc=0, scale=np.sqrt(kB * 1))
    A.append(np.sqrt(vn**2+vt**2))
print(np.std(A, ddof=1).round(3))
#The standard deviation is smaller than 1. It's about the standard deviation of a normalized gauss function. 
#So the deviation comes from the tangential component and the normal component is constant. 


#Berechnung der Geschwindigkeit im Gesamtsystem nach Zeit gewichtet
L = 2
d = 2
r = ((L/2)**2+(d/2)**2)**0.5
#Gerade: (x, y) = (x0, y0) + k*(vx, vy)
#Kreis Gleichung: (x-L/2)**2+(y)**2 == r**2:
#Lösen dieses Gleichungsystems

def linker_Kreis(x0, y0, vx, vy):
        a = 0
        b = 0
        c = 0
        q = 0
        #Lösen des Gleichungssystems
        q = x0+L/2 #Negativer Kreis
        a = vx**2+vy**2
        b = 2*(q*vx+y0*vy)
        c = q**2+y0**2-r**2
        if x0 < 0:    
            k = (-b + (b**2-4*a*c)**0.5)/(2*a)
        if x0 >= 0:
            k = (-b + (b**2-4*a*c)**0.5)/(2*a) 

        x = x0 + k*vx
        y = y0 + k*vy
        #print(x)
        if x > 0:
            return rechter_Kreis(x0, y0, vx, vy)
        return x, y

def rechter_Kreis(x0, y0, vx, vy):
        a = 0
        b = 0
        c = 0
        q = 0
        #Lösen des Gleichungssystems
        q = x0-L/2 #Positiver Kreis
        a = vx**2+vy**2
        b = 2*(q*vx+y0*vy)
        c = q**2+y0**2-r**2
        if x0 < 0:    
            k = (-b + (b**2-4*a*c)**0.5)/(2*a)
        if x0 >= 0:
            k = (-b + (b**2-4*a*c)**0.5)/(2*a) 
            
        x = x0 + k*vx
        y = y0 + k*vy 

        if x < 0:
            return linker_Kreis(x0, y0, vx, vy)
        return x, y

#Startposition und Startgeschwindigkeit des Teilchens
x0 = -2
y0 = 0
vx = 4
vy = 1

x_new = x0
y_new = y0
length = []
for i in range(0, 10000): #Anzahl reflektionen
    kB = 1
    vn = np.random.rayleigh(scale=np.sqrt(kB * 1))
    vt = np.random.normal(loc=0, scale=np.sqrt(kB * 1))
    vx = -vn*(x_new%2-1)-vt*(1-(x_new%2-1)**2)**0.5 
    vy = -vn*(1-(x_new%2-1)**2)**0.5+vt*(x_new%2-1) 

    #Hier werden die Funktionen für den Schnittpunkt aufgerufen. Abhängig von Startposition wird 
    #rechter oder linker Kreis gewählt. 

    if x_new > 0:
        x, y = rechter_Kreis(x_new, y_new, vx, vy) 
    else:
        x, y = linker_Kreis(x_new, y_new, vx, vy)
    #Berechnung der Distanz von Anfangswert zu Schnittpunkt
    l = ((x-x_new)**2+(y-y_new)**2)**0.5
    l/(vx**2+vy**2)**0.5
    length.append(l)
    x_new = x
    y_new = y
print(np.std(length, ddof=1).round(3)) #Berechnung der Standardabweichung 

# Task 3

d=0.1
T_c=1.0
T_h=2.0
alpha=rng.uniform(0,1)



# Task 4
