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
    T = 0.47# Adult tau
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

    t_ADOL = sol.t
    a_ADOL = sol.y[0]
    p_ADOL = sol.y[1]
    h_ADOL = sol.y[2]

    org_sol = scipy.integrate.solve_ivp(org_equation, [0, 100], [init_a_condition, init_p_condition])
    org_a = sol.y[0]
    org_p = sol.y[1]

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

    t_YA = sol.t
    a_YA = sol.y[0]
    p_YA = sol.y[1]
    h_YA = sol.y[2]

    # Joint Plot of all things for Adolescents
    fig3, ax67 = plt.subplots(1, 2, figsize=(10,6), sharex=False, sharey=True)
    ax67[0].plot(t_ADOL, a_ADOL, label="A(t)")
    ax67[0].plot(t_ADOL, p_ADOL, label="P(t)")
    ax67[0].plot(t_ADOL, h_ADOL, label="H(t)")
    ax67[0].set_xlabel("t (Adolescents)")
    ax67[0].set_ylabel("Proportion of Population")
    ax67[0].set_title("A(t) and P(t) and H(t) for Adolescents")
    ax67[0].grid()
    ax67[0].legend()
    ax67[1].plot(t_YA, a_YA, label="A(t)")
    ax67[1].plot(t_YA, p_YA, label="P(t)")
    ax67[1].plot(t_YA, h_YA, label="H(t)")
    ax67[1].set_xlabel("t (YA)")
    ax67[1].set_ylabel("Proportion of Population")
    ax67[1].set_title("A(t) and P(t) and H(t) for YA")
    ax67[1].grid()
    ax67[1].legend()
    
    import os
    print(os.getcwd())

    plt.tight_layout()
    plt.savefig("A(t)_and_P(t)_and_H(t)_graph_for_YA_AND_Adolescent.png")

if __name__ == "__main__":
    main()