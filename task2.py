import numpy as np
import main as refl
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

        q = x0+L/2 #Negativer Kreis
        a = vx**2+vy**2
        b = 2*(q*vx+y0*vy)
        c = q**2+y0**2-r**2
   
        k1 = (-b + (b**2-4*a*c)**0.5)/(2*a)

        k2 = (-b - (b**2-4*a*c)**0.5)/(2*a) 
        k = max(k1, k2, key=abs)
        #x1 = x0 + k1*vx
        #x2 = x0 + k2*vx
        x = x0 + k*vx
        y = y0 + k*vy

        '''
        if x1 > x2 and vx > 0:
            x = x1
            y = y0 + k1*vy
        else:
            x = x2
            y = y0 + k2*vy
        '''

        #print(x)
        if x > 0:
            return rechter_Kreis(x0, y0, vx, vy)
        return x, y

def rechter_Kreis(x0, y0, vx, vy):
        a = 0
        b = 0
        c = 0
        q = 0

        q = x0-L/2 #Positiver Kreis
        a = vx**2+vy**2
        b = 2*(q*vx+y0*vy)
        c = q**2+y0**2-r**2

        k1 = (-b + (b**2-4*a*c)**0.5)/(2*a)

        k2 = (-b - (b**2-4*a*c)**0.5)/(2*a) 
        k = max(k1, k2, key=abs)
        #x1 = x0 + k1*vx
        #x2 = x0 + k2*vx
        x = x0 + k*vx
        y = y0 + k*vy

        '''
        if x1 > x2 and vx > 0:
            x = x1
            y = y0 + k1*vy
        else:
            x = x2
            y = y0 + k2*vy
        '''


        if x < 0:
            return linker_Kreis(x0, y0, vx, vy)
        return x, y
x0 = -1
y0 = 0

x_new = x0
y_new = y0
length = []
x_new = x0
y_new = y0
x_old = 0
y_old = 0
positions = 0
length = []
for i in range(0, 10000): #Anzahl reflektionen
    kB = 1
    vn = np.random.rayleigh(scale=np.sqrt(kB * 1))
    vt = np.random.normal(loc=0, scale=np.sqrt(kB * 1))
    vx = -vn*(x_new%2-1)-vt*(1-(x_new%2-1)**2)**0.5 #Noch nicht korrekt
    vy = -vn*(1-(x_new%2-1)**2)**0.5+vt*(x_new%2-1) #Noch nicht korrekt

    #Hier werden die Funktionen für den Schnittpunkt aufgerufen. Abhängig von Startposition wird 
    #rechter oder linker Kreis gewählt. 
    if x_new > 0:
        positions = rechter_Kreis(x_new, y_new, vx, vy)
        x_old = positions[0]
        y_old = positions[1]
    elif x_new <= 0:
        positions = linker_Kreis(x_new, y_new, vx, vy)
        x_old = positions[0]
        y_old = positions[1]
    #Berechnung der Distanz von Anfangswert zu Schnittpunkt
    l = ((x_old-x_new)**2+(y_old-y_new)**2)**0.5
    l/(vx**2+vy**2)**0.5
    length.append(l)
    x_new = x_old
    y_new = y_old
print(np.std(length, ddof=1).round(3)) #Berechnung der Standardabweichung 

