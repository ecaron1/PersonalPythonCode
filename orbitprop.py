#  Eva Caron 4/14/2026 Section:0104 Honor Pledge: I pledge on my honor that I have not given or received any unauthorized assistance on this 
# assignment.


import numpy as np
import matplotlib.pyplot as plt


# Define constants
mue_E = 3.986e14 #m^3/s^-2
R_e = 6.371e6 #m



def acc(r):
    a = -((mue_E)/np.linalg.norm(r)**3)*r
    return a


def propagate(r0, v0, dt, n):
    rt = np.zeros((n+1, 2))
    vt = np.zeros((n+1, 2))
    tt = np.arange(0, (n+1)*dt, dt)

    rt[0] = r0
    vt[0] = v0

    for i in range(n):
        a0 = acc(rt[i])
        r_i = rt[i] + (vt[i]*dt) + (0.5*a0*(dt**2))
        a_i = acc(r_i)
        v_i = vt[i] + 0.5*(a0 + a_i)*dt

        rt[i+1] = r_i
        vt[i+1] = v_i

    return rt, vt, tt



def main():
    r0 = np.array([7.0e6, 0.0])
    v0 = np.array([0.0, 7800.0])
    dt = 0.1
    n = 72000

    rt, vt, t = propagate(r0, v0, dt, n)
    alt = np.linalg.norm(rt, axis =1) - R_e

    plt.figure()
    plt.plot(t, alt)
    plt.scatter(t[np.argmax(alt)], np.max(alt), color = 'red', label = "Maximum Altitude" )
    plt.xlabel("Time (s)")
    plt.ylabel("Altitude (m)")
    plt.title("Altitude vs Time")
    plt.legend(loc='lower right') 
    plt.savefig("alt_vs_time.png")  


    plt.scatter(rt[:,0], rt[:,1], s=1, label="Orbit Trajectory")
    plt.scatter(0, 0, color='red', label="Earth Center")
    plt.xlabel("x (m)")
    plt.ylabel("y (m)")
    plt.title("Orbit Trajectory")
    plt.legend(loc='lower right')
    plt.axis('equal')
    plt.savefig("orbit.png")





    #pass # placeholder




if __name__ == "__main__":
    main()