import numpy as np

def naca0012(n=100, chord=0.3):
    x = (1 - np.cos(np.linspace(0, np.pi, n))) / 2 * chord
    t = 0.12
    yt = 5*t*chord*(0.2969*np.sqrt(x/chord) - 0.1260*(x/chord)
                     - 0.3516*(x/chord)**2 + 0.2843*(x/chord)**3
                     - 0.1015*(x/chord)**4)
    x_upper, y_upper = x, yt
    x_lower, y_lower = x[::-1], -yt[::-1]
    xs = np.concatenate([x_upper, x_lower])
    ys = np.concatenate([y_upper, y_lower])
    return xs, ys

xs, ys = naca0012(chord=0.3)
z0, z1 = 0.0, 0.1

with open("wing.stl", "w") as f:
    f.write("solid wing\n")
    n = len(xs)
    for i in range(n):
        j = (i+1) % n
        x0,y0,x1,y1 = xs[i],ys[i],xs[j],ys[j]
        f.write("facet normal 0 0 -1\nouter loop\n")
        f.write(f"vertex {x0} {y0} {z0}\nvertex {x1} {y1} {z0}\nvertex {x1} {y1} {z1}\n")
        f.write("endloop\nendfacet\n")
        f.write("facet normal 0 0 -1\nouter loop\n")
        f.write(f"vertex {x0} {y0} {z0}\nvertex {x1} {y1} {z1}\nvertex {x0} {y0} {z1}\n")
        f.write("endloop\nendfacet\n")
    f.write("endsolid wing\n")

print("wing.stl created")
