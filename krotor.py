import math
pi = math.pi
#Classical kicked rotor implemented directly
def integ_rotor(init_theta,init_p,kick_strength,kick_period,total_kicks = 10000,time_step = 0.1, I =1): 
    p = [init_p]
    theta = [init_theta]

    p_i = init_p
    theta_i = init_theta
    kick_num = 0
    time = 0
    t_list = [0]
    period_step = round(kick_period/time_step)

    while kick_num < total_kicks:
            time += time_step
            t_list.append(time)
            theta_i = (theta_i + p_i*time_step/I)%(2*pi)
            
            if round(time/time_step)%period_step == 0:
                p_i = (p_i + kick_strength*kick_period*math.sin(theta_i))
                kick_num += 1
            theta.append(theta_i)
            p.append(p_i)
    return t_list, p, theta

#Classical kicked rotor using chirikov standard map

def standard_rotor(init_theta,init_p,kick_strength,kick_period,total_kicks = 10000, I = 1):
    p = [init_p]
    theta = [init_theta]
    p_i = init_p
    theta_i = init_theta
    
    kick_num = 0
    time = 0
    t_list  =[0]
    
    while kick_num < total_kicks:
        kick_num += 1
        time += kick_period
        t_list.append(time)
        p_i = (p_i + kick_strength*kick_period*math.sin(theta_i))
        theta_i = (theta_i + kick_period*p_i/I)%(2*pi)
        p.append(p_i)
        theta.append(theta_i)
        
    return t_list, p, theta

def lyapunov(init_theta, init_p, kick_strength,
             kick_period, total_kicks=10000, I=1,
             delta=1e-8):

    theta1 = init_theta
    p1 = init_p
    theta2 = init_theta + delta
    p2 = init_p

    summation = 0
    for j in range(total_kicks):
        p1 = p1 + kick_strength*kick_period*math.sin(theta1)
        theta1 = (theta1 + kick_period*p1/I) % (2*pi)
        p2 = p2 + kick_strength*kick_period*math.sin(theta2)
        theta2 = (theta2 + kick_period*p2/I) % (2*pi)

        dtheta = (theta2 - theta1 + pi) % (2*pi) - pi
        dp = p2 - p1
        separation = math.sqrt(dtheta**2 + dp**2)
        if separation == 0:
            continue
        
        summation += math.log(separation/delta)
        theta2 = (theta1 + delta*dtheta/separation) % (2*pi)
        p2 = p1 + delta*dp/separation
    return summation/(total_kicks*kick_period)

def momentum_diffusion(init_theta, init_p, kick_strength,
                       kick_period, total_kicks=10000, I=1):

    del_p = [0 for i in range(total_kicks + 1)]
    N = len(init_theta) * len(init_p)

    for theta0 in init_theta:
        for p0 in init_p:
            t, p, theta = standard_rotor(theta0, p0, kick_strength,kick_period, total_kicks, I)
            for n in range(total_kicks + 1):
                del_p[n] += (p[n] - p0)**2
    del_p = [value/N for value in del_p]
    return del_p    