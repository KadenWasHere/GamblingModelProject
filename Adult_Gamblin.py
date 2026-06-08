import matplotlib.pyplot as plt
import numpy as np
import scipy.integrate


def main():

    ##_______Constants_______##
    mu = 1 / 15
    alpha = 0.095
    beta = 0.011
    phi = 0.0039
    psi = 0.11
    omega = phi + mu
    sigma = mu + psi
    G = 0.79# Adult gamma
    T = 0.47# Adult theta

    ##____Equations___##
    # dPdt = lambda A, P, S: (beta * A * (P/S)) + phi * A - psi * P - mu * P
    # dAdt = lambda A, P, S, N: (alpha * N * ((A+P)/S))- beta * A *(P/S) - phi * A + psi * P - mu * A
    # dNdt = lambda A, P, S, N: mu * S - alpha * N *((A+P) / S)- mu*N
    # S = lambda N, A, P: N + A + P 

    a_prime = lambda a, p: alpha*(1 - a - p)*(a + p)-beta * (a * p) + psi * p - omega * a
    p_prime = lambda a, p: beta * a * p + phi  * a - sigma * p
    ode_system = lambda a, p: np.array([a_prime(a, p), p_prime(a, p)])
    f = lambda t, z: ode_system(z[0], z[1])

    ##___Solving Diff EQ____##
    sol = scipy.integrate.solve_ivp(f, [0, 100], [0.29, 0.08])

    t = sol.t
    a = sol.y[0]
    p = sol.y[1]

    ah_prime = lambda a, p, h: alpha*(1 - a - p - h)*(a + p)-beta * (a * p) + psi * p - omega * a
    ph_prime = lambda a, p, h: beta * a * p + phi * a + h*(0.5*(14.0/15.0) - G * p) - sigma * p
    hode_system = lambda a, p, h: np.array([ah_prime(a, p, h), ph_prime(a, p, h), hh_prime(a, p, h)])
    hh_prime = lambda a, p, h: G * p * h - (0.5 * (14.0/15.0) + mu) * h
    fh = lambda t, z: hode_system(z[0], z[1], z[2])

    ##___Solving Diff EQ____##
    sol_og = scipy.integrate.solve_ivp(fh, [0, 100], [0.29, 0.08, 0.0002])
    th = sol_og.t
    ah = sol_og.y[0]
    ph = sol_og.y[1]
    hh = sol_og.y[2]

    ##__Graphing__##

    # A(t)
    fig1, ax1 = plt.subplots()
    ax1.plot(t, a)
    ax1.set_xlabel("t")
    ax1.set_ylabel("A(t)")
    ax1.set_ylim(0, 1)
    ax1.set_title("A(t) vs t")
    ax1.grid()
    plt.tight_layout()
    plt.savefig("A(t)_graph_Adult.png")

    # P(t)
    fig2, ax2 = plt.subplots()
    ax2.plot(t, p)
    ax2.set_xlabel("t")
    ax2.set_ylabel("p(t)")
    ax2.set_ylim(0, 1)
    ax2.set_title("P(t) vs t")
    ax2.grid()
    plt.tight_layout()
    plt.savefig("p(t)_graph_Adult.png")

    # Phase plot
    fig3, ax3 = plt.subplots()
    # create a grid
    uplimx = 1
    uplimy = 1
    x = np.linspace(0.0, uplimx, 20)
    y = np.linspace(0.0, uplimy, 20)
    X, Y = np.meshgrid(x, y)
    # calculate derivative at each point
    U = a_prime(X, Y)
    V = p_prime(X, Y)
    # normalize arrow length so they are all equal
    M = np.hypot(U, V)
    M[M == 0] = 1

    magnitude = np.sqrt(U**2 + V**2)

    quiver_plot = ax3.quiver(X, Y, U/M, V/M, magnitude, scale=25, color = 'k', cmap = 'plasma')
    # Label Plot
    ax3.set_xlabel("A(t)")
    ax3.set_ylabel("P(t)")
    ax3.set_title("Phase Plot for Adult Gambling")
    ax3.set_xlim(0, uplimx)
    ax3.set_ylim(0, uplimy)

    sol = scipy.integrate.solve_ivp(f, [0, 100], [0.29, 0.08])
    a_traj = sol.y[0]
    p_traj = sol.y[1]

    ax3.plot(a_traj, p_traj, color='blue', linewidth=1.5)
    ax3.plot(a_traj[0], p_traj[0], marker='o', ms=6, color='green', label="Start")
    ax3.plot(a_traj[-1], p_traj[-1], marker='o', ms=6, color='red', label="End")
    ax3.legend()

    plt.colorbar(quiver_plot, label='Vector Magnitude')
    plt.tight_layout()
    plt.savefig("Phase_plot_adult.png")

    # P vs A Trajectory

    fig4, ax4 = plt.subplots(1, 2)
    ax4[0].plot(a, p)
    ax4[0].set_xlabel(r"A$\left(t\right)$")
    ax4[0].set_ylabel(r"P$\left(t\right)$")
    ax4[0].set_title("P(t) vs A(t) Trajectory Adults without treatment")
    ax4[0].set_xlim(0, 1)
    ax4[0].set_ylim(0, 1)
    ax4[0].plot(a[0],p[0],marker='o', ms=5, color='green', label="Start",linestyle="None")
    ax4[0].plot(a[-1],p[-1],marker='o', ms=5, color='red', label="end", linestyle="None")
    # ax4[0].grid()

    ax4[1].plot(ah, ph, label="Original Trajectory")
    ax4[1].set_xlabel(r"A$\left(t\right)$")
    ax4[1].set_ylabel(r"P$\left(t\right)$")
    ax4[1].set_title("P(t) vs A(t) Trajectory Adults with Treatment")
    ax4[1].set_xlim(0, 1)
    ax4[1].set_ylim(0, 1)
    ax4[1].plot(ah[0],ph[0],marker='o', ms=5, color='green', label="Start",linestyle="None")
    ax4[1].plot(ah[-1],ph[-1],marker='o', ms=5, color='red', label="end", linestyle="None")
    ax4[1].legend()
    # ax4[1].grid()
    
    rng = np.random.default_rng()
    for i in range(8):
        init_a_condition = rng.random()
        # init_a_condition = rng.uniform(0.0, 0.8)
        init_p_condition = 1 - init_a_condition
        # init_p_condition = rng.uniform(0.0, 1-init_a_condition-0.0002-1e-6)
        sol = scipy.integrate.solve_ivp(f, [0, 100], [init_a_condition, init_p_condition])

        t = sol.t
        a = sol.y[0]
        p = sol.y[1]
        
        ax4[0].plot(a, p)
        ax4[0].plot(a[0],p[0],marker='o', ms=5, color='green')
        ax4[0].plot(a[-1],p[-1],marker='o', ms=5, color='red')

        org_sol = scipy.integrate.solve_ivp(fh, [0, 100], [init_a_condition, init_p_condition, 0.0002])
        
        org_a = org_sol.y[0]
        org_p = org_sol.y[1]
        print(org_sol.y[2])
        ax4[1].plot(org_a, org_p)
        ax4[1].plot(org_a[0],org_p[0],marker='o', ms=5, color='green')
        ax4[1].plot(org_a[-1],org_p[-1],marker='o', ms=5, color='red')  

    ax4[0].grid()
    ax4[1].grid()
    ax4[0].set_title("Model Without Treatment Adult")
    ax4[1].set_title("Model With Treatment Adult")
    plt.tight_layout()
    plt.legend()
    plt.savefig("P_vs_A_Traj_Adult.png")
    

if __name__ == "__main__":
    main()