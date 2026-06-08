import matplotlib.pyplot as plt
import scipy.integrate
import numpy as np

def main():
    ##____Constants For Adolescents____##
    alpha = 1.88
    beta = 0.953
    theta = (2/7)/2
    eta = 0.266
    mu = 1/1.75
    gamma = 0.18
    psi = 0
    G = 0.79# Adult gamma
    T = 0.47# Adult theta
    tau = 0.5*(1-mu)


    ##____Equations____##
    ## n = 1-(a+p+h)
    a_prime = lambda a, p, h: beta * (1 - (a + p + h)) * (a + p) + theta * p - alpha * a * p - (gamma + eta + mu) * a
    p_prime = lambda a, p, h: (alpha * a * p) + (gamma * a) - (theta + psi + mu + G * h + T) * p + tau * h 
    h_prime = lambda p, h: G *p * h + T * p - tau * h - mu * h
    
    ode_system = lambda a, p, h: np.array([a_prime(a, p, h), p_prime(a, p, h), h_prime(p, h)])
    f = lambda t, z: ode_system(z[0], z[1], z[2])

    # For original without treatment
    a_thing = lambda A, P: beta * (1-A-P) * (A + P) + theta * P - alpha * A * P - (gamma + eta + mu) * A
    p_thing = lambda A, P: alpha * A * P + gamma * A - (theta + psi + mu) * P

    org_ode_system = lambda A, P: np.array([a_thing(A, P), p_thing(A, P)])
    org_equation = lambda t, z: org_ode_system(z[0], z[1])

    ##___Solve__##
    total_pop = 305
    init_a_condition = 47 / total_pop
    init_p_condition = 7 / total_pop
    init_h_condition = 0

    sol = scipy.integrate.solve_ivp(f, [0, 100], [init_a_condition, init_p_condition, init_h_condition])

    t = sol.t
    a = sol.y[0]
    p = sol.y[1]
    h = sol.y[2]

    org_sol = scipy.integrate.solve_ivp(org_equation, [0, 100], [init_a_condition, init_p_condition])
    org_a = sol.y[0]
    org_p = sol.y[1]
    ##__Graphing__##

    # A(t)
    fig1, ax1 = plt.subplots()
    ax1.plot(t, a)
    ax1.set_xlabel("t")
    ax1.set_ylabel("A(t)")
    ax1.set_title("A(t) for YA")
    ax1.grid()
    plt.tight_layout()
    plt.savefig("A(t)_graph_Adolescent.png")

    # P(t)
    fig2, ax2 = plt.subplots()
    ax2.plot(t, p)
    ax2.set_xlabel("t")
    ax2.set_ylabel("p(t)")
    ax2.set_title("P(t) for YA")
    ax2.grid()
    plt.tight_layout()
    plt.savefig("p(t)_graph_Adolescent.png")

    # H(t)
    fig2, ax2 = plt.subplots()
    ax2.plot(t, h)
    ax2.set_xlabel("t")
    ax2.set_ylabel("H(t)")
    ax2.set_title("H(t) for YA")
    ax2.grid()
    plt.tight_layout()
    plt.savefig("H(t)_graph_Adolescent.png")

    # Joint Plot of all things for Adolescents
    fig3, ax67 = plt.subplots(1, 2, sharex=True, sharey=True)
    ax67[0].plot(t, a, label="A(t)")
    ax67[0].plot(t, p, label="P(t)")
    ax67[0].plot(t, h, label="H(t)")
    ax67[0].set_xlabel("t (Adolescents)")
    ax67[0].set_ylabel("Proportion of Population")
    ax67[0].set_title("A(t) and P(t) and H(t)")
    ax67[0].grid()
    ax67[0].legend()
    # plt.tight_layout()
    # plt.savefig("A(t)_and_P(t)_and_H(t)_graph_Adolescent.png")

    # P vs A Trajectory

    num_rows = 2
    num_columns = 1


    fig4, ax4 = plt.subplots(num_rows, num_columns)
    #Plot original Solution 
    ax4[0].plot(a, p, label="Original Trajectory")
    ax4[0].set_xlabel(r"A$\left(t\right)$")
    ax4[0].set_ylabel(r"P$\left(t\right)$")
    ax4[0].plot(a[0],p[0],marker='o', ms=5, color='green', label="Start",linestyle="None")
    ax4[0].plot(a[-1],p[-1],marker='o', ms=5, color='red', label="end", linestyle="None")
    ax4[0].legend()

    ax4[1].plot(org_a, org_p, label="Original Trajectory")
    ax4[1].set_xlabel(r"A$\left(t\right)$")
    ax4[1].set_ylabel(r"P$\left(t\right)$")
    ax4[1].plot(org_a[0],org_p[0],marker='o', ms=5, color='green', label="Start",linestyle="None")
    ax4[1].plot(org_a[-1],org_p[-1],marker='o', ms=5, color='red', label="end", linestyle="None")
    ax4[1].legend()

    
    #Plot Random Trajectories
    rng = np.random.default_rng()
    for i in range(8):
        #For Condition with treatment
        init_a_condition = rng.integers(1, 150) / total_pop
        init_p_condition = 1 - init_a_condition
        sol = scipy.integrate.solve_ivp(f, [0, 100], [init_a_condition, init_p_condition, init_h_condition])

        t = sol.t
        a = sol.y[0]
        p = sol.y[1]
        h = sol.y[2]
        
        ax4[0].plot(a, p)
        ax4[0].plot(a[0],p[0],marker='o', ms=5, color='green')
        ax4[0].plot(a[-1],p[-1],marker='o', ms=5, color='red')

        # For condition without treatment
        org_sol = scipy.integrate.solve_ivp(org_equation, [0, 100], [init_a_condition, init_p_condition])

        org_a = org_sol.y[0]
        org_p = org_sol.y[1]
        ax4[1].plot(org_a, org_p)
        ax4[1].plot(org_a[0],org_p[0],marker='o', ms=5, color='green')
        ax4[1].plot(org_a[-1],org_p[-1],marker='o', ms=5, color='red')

    ax4[0].grid()
    ax4[1].grid()
    ax4[0].set_title("Model With Treatment Adolescent")
    ax4[1].set_title("Model Without Treatment Adolescent")
    plt.tight_layout()
    plt.legend()
    plt.savefig("P_vs_A_Traj_Adolescent.png")

    # Phase Plot

    fig3, ax3 = plt.subplots()
    # create a grid
    uplimx = 1
    uplimy = 1
    uplimh = 1
    x = np.linspace(0.0, uplimx, 20)
    y = np.linspace(0.0, uplimy, 20)
    h = np.linspace(0.0, uplimh, 20)
    X, Y = np.meshgrid(x, y)
    # calculate derivative at each point
    U = a_prime(X, Y, 0)
    V = p_prime(X, Y, 0)
    # normalize arrow length so they are all equal
    M = np.hypot(U, V)

    magnitude = np.sqrt(U**2 + V**2)

    quiver_plot = ax3.quiver(X, Y, U/M, V/M, magnitude, scale=25, color='k', cmap='plasma')
    # Label Plot
    ax3.set_xlabel("A(t)")
    ax3.set_ylabel("P(t)")
    ax3.set_title("Phase Plot For Adolescents")
    ax3.set_xlim(0, uplimx)
    ax3.set_ylim(0, uplimy)

    init_a_condition = 47 / total_pop
    init_p_condition = 7 / total_pop
    init_h_condition = 0
    sol = scipy.integrate.solve_ivp(f, [0, 100], [init_a_condition, init_p_condition, init_h_condition])
    a_traj = sol.y[0]
    p_traj = sol.y[1]
    ax3.plot(a_traj, p_traj, color='blue', linewidth=1.5)
    ax3.plot(a_traj[0], p_traj[0], marker='o', ms=6, color='green', label="Start")
    ax3.plot(a_traj[-1], p_traj[-1], marker='o', ms=6, color='red', label="End")
    ax3.legend()
    
    plt.colorbar(quiver_plot, label='Vector Magnitude')
    plt.tight_layout()
    plt.savefig("Phase_plot_Adolescent.png")

    ##___________________YA________________________##

    ##___Constants for YA__##
    alpha = 0.019
    beta = 0.412
    theta = 0.052
    eta = 0.093
    mu = 1/5.3
    gamma = 0.04
    psi = 0.042
    G = 0.79# Adult gamma
    T = 0.47# Adult tau
    tau = 0.5*(1-mu)

    ##____Equations____##
    ## n = 1-(a+p+h)
    a_prime = lambda a, p, h: beta * (1 - (a + p + h)) * (a + p) + theta * p - (gamma + eta + mu) * a
    p_prime = lambda a, p, h: (alpha * a * p) + (gamma * a) - (theta + psi + mu + G * h + T) * p + tau * h 
    h_prime = lambda p, h: G *p * h + T * p - tau * h - mu * h
    
    ode_system = lambda a, p, h: np.array([a_prime(a, p, h), p_prime(a, p, h), h_prime(p, h)])
    f = lambda t, z: ode_system(z[0], z[1], z[2])

    # For original without treatment
    a_thing = lambda A, P: beta * (1-A-P) * (A + P) + theta * P - alpha * A * P - (gamma + eta + mu) * A
    p_thing = lambda A, P: alpha * A * P + gamma * A - (theta + psi + mu) * P

    org_ode_system = lambda A, P: np.array([a_thing(A, P), p_thing(A, P)])
    org_equation = lambda t, z: org_ode_system(z[0], z[1])

    org_sol = scipy.integrate.solve_ivp(org_equation, [0, 100], [init_a_condition, init_p_condition])
    org_a = sol.y[0]
    org_p = sol.y[1]
    ##___Solve__##
    total_pop = 253 + 36 + 16
    init_a_condition = 36 / total_pop
    init_p_condition = 16 / total_pop
    init_h_condition = 0

    sol = scipy.integrate.solve_ivp(f, [0, 1000], [init_a_condition, init_p_condition, init_h_condition])

    t = sol.t
    a = sol.y[0]
    p = sol.y[1]
    h = sol.y[2]

    ##__Graphing__##

    # A(t)
    fig5, ax5 = plt.subplots()
    ax5.plot(t, a)
    ax5.set_xlabel("t")
    ax5.set_ylabel("A(t)")
    ax5.set_title("A(t) for YA")
    ax5.grid()
    plt.tight_layout()
    plt.savefig("A(t)_graph_YA.png")

    # P(t)
    fig6, ax6 = plt.subplots()
    ax6.plot(t, p)
    ax6.set_xlabel("t")
    ax6.set_ylabel("p(t)")
    ax6.set_title("P(t) for YA")
    ax6.grid()
    plt.tight_layout()
    plt.savefig("p(t)_graph_YA.png")

    # H(t)
    fig7, ax7 = plt.subplots()
    ax7.plot(t, h)
    ax7.set_xlabel("t")
    ax7.set_ylabel("H(t)")
    ax7.set_title("H(t) for YA")
    ax7.grid()
    plt.tight_layout()
    plt.savefig("H(t)_graph_YA.png")

    # Joint Plot of all things for YA
    # fig3, ax3 = plt.subplots()
    ax67[1].plot(t, a, label="A(t)")
    ax67[1].plot(t, p, label="P(t)")
    ax67[1].plot(t, h, label="H(t)")
    ax67[1].set_xlabel("t (YA)")
    ax67[1].set_ylabel("Proportion of Population")
    ax67[1].set_title("A(t) and P(t) and H(t) for YA")
    ax67[1].grid()
    ax67[1].legend()
    plt.tight_layout()
    plt.savefig("A(t)_and_P(t)_and_H(t)_graphs_for_YA_and_ADOL.png")

    # P vs A Trajectory

    fig8, ax8 = plt.subplots(2, 1)
    ax8[0].plot(a, p, label="Original Trajectory")
    ax8[0].set_xlabel(r"A$\left(t\right)$")
    ax8[0].set_ylabel(r"P$\left(t\right)$")
    ax8[0].plot(a[0],p[0],marker='o', ms=5, color='green', label="Start",linestyle="None")
    ax8[0].plot(a[-1],p[-1],marker='o', ms=5, color='red', label="end", linestyle="None")
    ax8[0].legend()

    ax8[1].plot(org_a, org_p, label="Original Trajectory")
    ax8[1].set_xlabel(r"A$\left(t\right)$")
    ax8[1].set_ylabel(r"P$\left(t\right)$")
    ax8[1].plot(org_a[0], org_p[0],marker='o', ms=5, color='green', label="Start",linestyle="None")
    ax8[1].plot(org_a[-1], org_p[-1],marker='o', ms=5, color='red', label="end", linestyle="None")
    ax8[1].legend()


    rng = np.random.default_rng()
    for i in range(8):
        init_a_condition = rng.integers(1, 150) / total_pop
        init_p_condition = 1 - init_a_condition
        sol = scipy.integrate.solve_ivp(f, [0, 100], [init_a_condition, init_p_condition, init_h_condition])

        a = sol.y[0]
        p = sol.y[1]

        org_sol = scipy.integrate.solve_ivp(org_equation, [0, 100], [init_a_condition, init_p_condition])
        org_a = org_sol.y[0]
        org_p = org_sol.y[1]

        # Plotting traj for treatment group
        ax8[0].plot(a, p)
        ax8[0].plot(a[0],p[0],marker='o', ms=5, color='green')
        ax8[0].plot(a[-1],p[-1],marker='o', ms=5, color='red')

        #Traj for without treatment
        ax8[1].plot(org_a, org_p)
        ax8[1].plot(org_a[0],org_p[0],marker='o', ms=5, color='green')
        ax8[1].plot(org_a[-1],org_p[-1],marker='o', ms=5, color='red')
    ax8[1].set_title("Model Without Treatment For YA")
    ax8[0].set_title("Model With Treatment For YA")


    ax8[0].grid()
    ax8[1].grid()
    plt.tight_layout()
    plt.legend()
    plt.savefig("P_vs_A_Traj_YA.png")

    # Phase Plot

    fig9, ax9 = plt.subplots()
    # create a grid
    uplimx = 1
    uplimy = 1
    x = np.linspace(0.0, uplimx, 20)
    y = np.linspace(0.0, uplimy, 20)
    X, Y = np.meshgrid(x, y)

    # calculate derivative at each point
    def deriv(a, p):
        h = 0
        dAdt = a_prime(a, p, h)
        dPdt = p_prime(a, p, h)
        return dAdt, dPdt
    U, V = deriv(X, Y)
    # normalize arrow length so they are all equal
    M = np.hypot(U, V)

    magnitude = np.sqrt(U**2 + V**2)

    quiver_plot = ax9.quiver(X, Y, U/M, V/M, magnitude, scale=25, color= 'k', cmap='plasma')
    # Label Plot
    ax9.set_xlabel("A(t)")
    ax9.set_ylabel("P(t)")
    ax9.set_title("Phase Plot For YA")
    ax9.set_xlim(0, 1)
    ax9.set_ylim(0, 1)

    init_a_condition = 36 / total_pop
    init_p_condition = 16 / total_pop
    init_h_condition = 0

    sol = scipy.integrate.solve_ivp(f, [0, 100], [init_a_condition, init_p_condition, init_h_condition])

    a_traj = sol.y[0]
    p_traj = sol.y[1]

    ax9.plot(a_traj, p_traj, color='blue', linewidth=1.5)
    ax9.plot(a_traj[0], p_traj[0], marker='o', ms=6, color='green', label="Start")
    ax9.plot(a_traj[-1], p_traj[-1], marker='o', ms=6, color='red', label="End")
    ax9.legend()

    plt.colorbar(quiver_plot, label='Vector Magnitude')
    plt.tight_layout()
    plt.savefig("Phase_plot_YA.png")

if __name__ == "__main__":
    main()