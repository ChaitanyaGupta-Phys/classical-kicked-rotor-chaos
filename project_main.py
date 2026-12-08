#Project_ChaitanyaGupta_2411055
from Library import lin_reg
from krotor import integ_rotor, standard_rotor, lyapunov, momentum_diffusion
import matplotlib.pyplot as plt
import math

pi = math.pi

#Kick Number Dependence

init_theta = pi/2
init_p = 0
kick_strength = 0.1
kick_period = 0.5

p_list = []
theta_list = []
t_list = []
kick_list = [10,20,30,40,50,100,200,300,400,500,1000]

for i in kick_list:
    t,p,theta = integ_rotor(init_theta, init_p, kick_strength, kick_period,i)
    p_list.append(p)
    theta_list.append(theta)
    t_list.append(t)

for i in range(len(kick_list)):
    plt.scatter(theta_list[i], p_list[i], label = f'Kick Number = {kick_list[i]}', s = 0.1)
    plt.xlabel('θ')
    plt.ylabel('p')
    plt.show()

#Init_P dependence
p_init = [i*pi for i in [0,0.5,1.9,2,2.5,3.6,3.8,3.9]]
for i in p_init:
    t,p,theta = integ_rotor(init_theta, i, kick_strength,kick_period)
    plt.scatter(theta, p, label = f'init momentum = {round(i/pi,3)}π', s= 0.1)
    plt.xlabel('θ')
    plt.ylabel('p')
    plt.show()

init_theta = pi/2
p_init = 3.8*pi
t,p,theta = standard_rotor(init_theta, p_init, 0.1, 0.5)
plt.scatter(theta, p, label = f'Init momentum = {p_init/pi}', s = 0.1)
plt.xlabel('θ')
plt.ylabel('p')
plt.show()

init_theta = pi/2
p_init = 3.9*pi
t,p,theta = standard_rotor(init_theta, p_init, 0.1, 0.5)
plt.scatter(theta, p, label = f'Init momentum = {p_init/pi}', s = 0.1)
plt.xlabel('θ')
plt.ylabel('p')
plt.show()

##Init_Theta dependence

theta_init = [0.1*i*pi for i in range(0,21)]

init_p = 0
for i in theta_init:
    t,p,theta = standard_rotor(i, init_p, kick_strength, kick_period)
    plt.scatter(theta, p, label = f'init theta = {round(i/pi,3)}π', s= 0.1)
    plt.xlabel('θ')
    plt.ylabel('p')
    plt.legend(loc = 'upper right')
    plt.show()

init_p = 3.8*pi

for i in theta_init:
    t,p,theta = standard_rotor(i, init_p, kick_strength, kick_period)
    plt.scatter(theta, p, label = f'init theta = {round(i/pi,3)}π', s= 0.1)
    plt.xlabel('θ')
    plt.ylabel('p')
    plt.legend(loc = 'upper right')
    plt.show()

init_p = 3.9*pi
for i in theta_init:
    t,p,theta = standard_rotor(i, init_p, kick_strength, kick_period)
    plt.scatter(theta, p, label = f'init theta = {round(i/pi,3)}π', s= 0.1)
    plt.xlabel('θ')
    plt.ylabel('p')
    plt.legend(loc = 'upper right')
    plt.show()

#Chaos and dependence on kick strength

T = 0.5
init_theta = [0, pi/4, pi/2, 3*pi/4, pi, 5*pi/4, 3*pi/2, 7*pi/4]
init_p = [0, pi, 2*pi, 3*pi, 4*pi, 5*pi, 6*pi, 7*pi, 8*pi]

kick_strengths = [2.0,3.0,3.8865,5.0,8.0,11.0]

for K in kick_strengths:
    plt.figure(figsize=(8, 6))

    for theta0 in init_theta:
        for p0 in init_p:
            t, p, theta = standard_rotor(
                theta0, p0, K, T, 1000
            )
            plt.scatter(theta, p, s = 0.1)

    plt.xlabel(r'$\theta$')
    plt.ylabel(r'$p$')
    plt.title(f'Phase space for K = {K}')
    plt.show()          

#Lyapunov exponent as function of kick strength
init_theta = 0
init_p = 1
kick_strength = [0.1*i for i in range(1,1001)]
kick_period = 0.5
lyapunov_val = []
for i in kick_strength:
    lyapunov_val.append(lyapunov(init_theta, init_p, i, kick_period))
plt.scatter(kick_strength, lyapunov_val,s = 0.1)
plt.xlabel('Kick Strength')
plt.ylabel('λ')
plt.title('Lyapunov exponent as function of kick strength')
plt.show()
print(f'λ at K=3 is {lyapunov_val[kick_strength.index(3)]}')
print(f'λ at K=6 is {lyapunov_val[kick_strength.index(6)]}')
#Lyapunov exponent as function of kick number
init_theta = 0
init_p = 1
kick_num = [i for i in range(1,1001)]
kick_strength = 5.0
kick_period = 0.5
lyapunov_val = []
for i in kick_num:
    lyapunov_val.append(lyapunov(init_theta, init_p, kick_strength, kick_period,i))
plt.scatter(kick_num, lyapunov_val,s = 0.1)
plt.xlabel('Kick Number')
plt.ylabel('λ')
plt.title('Lyapunov exponent as function of kick number')
plt.show()

  
#Evolution plots for delta perturbation for high and low lyapunov constants
init_p = 1
init_theta = pi/2
K1 = 3
K2 = 6
delta = 1E-8
kick_period = 0.5

t,p1_unpert,theta1_unpert = standard_rotor(init_theta, init_p, K1, kick_period)
t,p1_pert,theta1_pert = standard_rotor(init_theta + delta, init_p, K1, kick_period)
t,p2_unpert,theta2_unpert = standard_rotor(init_theta, init_p, K2, kick_period)
t,p2_pert,theta2_pert = standard_rotor(init_theta + delta, init_p, K2, kick_period)

plt.scatter(theta1_unpert,p1_unpert, label = 'Unperturbed rotor', s= 0.1, color = 'blue')
plt.scatter(theta1_pert,p1_pert, label = 'Perturbed rotor', s= 0.1, color = 'red')
plt.title('Phase space plot for Lyapunov exponent = 0.001, K = 3')
plt.xlabel('θ')
plt.ylabel('p')
plt.legend()
plt.show()


plt.scatter(theta2_unpert,p2_unpert, label = 'Unperturbed rotor', s= 0.1, color = 'blue')
plt.scatter(theta2_pert,p2_pert, label = 'Perturbed rotor', s= 0.1, color = 'red')
plt.xlabel('θ')
plt.ylabel('p')
plt.title('Phase space plot for Lyapunov exponent = 0.621, K = 6')
plt.legend()
plt.show()

#Momentum Diffusion as function of kick number
init_theta = [0, pi/4, pi/2, 3*pi/4, pi, 5*pi/4, 3*pi/2, 7*pi/4]
init_p = [0, pi, 2*pi, 3*pi, 4*pi, 5*pi, 6*pi, 7*pi, 8*pi]
kick_strength = 12
kick_period = 0.5
del_p = momentum_diffusion(init_theta, init_p, kick_strength, kick_period)
kick_num = [i for i in range(0,10001)]

plt.scatter(kick_num,del_p,s = 0.01)
plt.xlabel('Number of kicks')
plt.ylabel('⟨(∆pN)^2⟩')
plt.title('Momentum diffusion as function of kick number')
plt.show()

#Momentum Diffusion as function of kick number fitting to power law

y = [math.log(i) for i in del_p[1:]]
x = [math.log(i) for i in kick_num[1:]]

intercept, error_intercept, slope, error_slope, r2 = lin_reg(x, y)

x_func = [0.01*i for i in range(0,1000)]
y_func = [slope*i + intercept for i in x_func]
plt.scatter(x, y, s = 1, label = '(N,⟨(∆pN)^2⟩)')
plt.plot(x_func,y_func, label = 'Fitting Curve')
plt.xlabel('log(N)')
plt.ylabel('log(⟨(∆pN)^2⟩)')
plt.title('Fitting using power law')
plt.legend(loc = 'upper left')
plt.show()

print(f'β = {slope}±{error_slope}')
print(f'lnD = {intercept}±{error_intercept}')
print(f'r2 = {r2}')
