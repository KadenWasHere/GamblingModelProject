# %%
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

## Additioanl Constants for Adolescents
# %%
omega = gamma + eta + mu
sigma = theta + psi + mu
kappa = sigma + (mu * T) / (tau + mu)

## Reproductive Number for Adolescents
# %%
R = (beta*(kappa+gamma)+gamma*theta) / (omega*kappa)
print("Adolescent mu: ", mu)
print("Adolescent beta: ", beta)
print("Asolescent gamma: ", gamma)
print("Adolescent Reproduction: ", R)


##___Constants for YA__##
# %%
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

## Additioanl Constants for Adolescents
# %%
omega = gamma + eta + mu
sigma = theta + psi + mu
kappa = sigma + (mu * T) / (tau + mu)

## Reproductive Number for Adolescents
# %%
R = (beta*(kappa+gamma)+gamma*theta) / (omega*kappa)
print("ya mu: ", mu)
print("ya beta: ", beta)
print("ya gamma: ", gamma)
print("ya Reproduction: ", R)
# %%
