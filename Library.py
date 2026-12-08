import math 
from math import sqrt
import copy
pi = math.pi
#=======================================================================================================================

#Factorial calculator
def factorial(n):
    if n == 0:
        return 1
    else:
        return n*factorial(n-1) #Recursive Condition

#=======================================================================================================================
    
#LCG random number generated with lists
def lcg_gen(n,seed): 
    a = 1103515245
    c = 12345
    m = 32768
    count = 0
    random_list =[]
    x_init = seed
    while count<n:
        x_random_int = (a*x_init+c)%m
        x_random = x_random_int/m
        random_list.append(x_random)
        x_init = x_random
        count += 1
    return random_list

#=======================================================================================================================
    
#Complex numbers
class Complex:
    def __init__(self,real,imag):
        self.r = real
        self.i = imag
    def display(self): #Printing the complex class for positive, negative and zero value of imaginary part
        if self.i > 0:
            print(f'{self.r} + i{self.i}')
        elif self.i < 0:
            print(f'{self.r} - i{-self.i}')
        elif self.i == 0:
            print(f'{self.r}')
    def conjugate(self): #Conjugate defining for a complex number
        return Complex(self.r, -self.i)
    def __add__(c1,c2): #Special method does not require typing c1.add(c2) instead c1+c2 yields the same result as c1.add(c2)
        return Complex(c1.r + c2.r, c1.i + c2.i)
    def __sub__(c1,c2): #Special method does not require typing c1.subtract(c2) instead c1-c2 yields the same result as c1.subtract(c2)
        return Complex(c1.r - c2.r, c1.i - c2.i)
    def __mul__(c1,c2): ##Special method does not require typing c1.multiply(c2) instead c1*c2 yields the same result as c1.multiply(c2)
        return Complex(c1.r*c2.r - c1.i*c2.i, c1.r*c2.i+c2.r*c1.i)
    def __truediv__(c1,c2): #Special method does not require typing c1.divide(c2) instead c1/c2 yields the same result as c1.divide(c2)
        denom = (c2.r)**2 + c2.i**2
        return Complex((c1.r*c2.r + c1.i*c2.i)/denom, (c2.r*c1.i-c1.r*c2.i)/denom)

#=======================================================================================================================

#LCG random number - one number when called. 
class LCG:
    def __init__(self,seed = 0): #Seed conditions
        self.state = seed
        self.a =1103515245
        self.c = 12345
        self.m = 32768
    def rannum(self): #Call function by self.rannum()
        self.state = (self.a*self.state+self.c)%self.m #Random number generated and self.state updated to the random number, next number will use this 
        return self.state/self.m

#=======================================================================================================================

#Reading Matrix from a File
def build_mat(filename):
    with open(filename,'r') as mat:
        A = []
        for line in mat:
            row_val = line.split()
            row_dat = [float(val) for val in row_val]
            A.append(row_dat)
    return A

#Matrix Multiplication
def multiply_matrix(m1,m2):
    mult_matrix = []
    for i in range(0,len(m1)):
        multiplication_row = m1[i]
        row = []
        for j in range(0,len(m2[0])):
            element = 0
            for k in range (0,len(m2)):
                element = element + multiplication_row[k]*m2[k][j]
            row.append(element)
        mult_matrix.append(row)
    return mult_matrix

#Matrix Transposer
def transpose(matrix):
    transposed = [[matrix[j][i] for j in range(len(matrix))] for i in range(len(matrix[0]))]
    return transposed

def inverse_mat(A):
    n = len(A)
    Ident_mat = [[0 for j in range(n)] for i in range(n)]
    for i in range(n):
        Ident_mat[i][i] = 1   
    A_inv = []    
    symmetry = check_sym(A)
    if symmetry is True:
        cholesky(A)
        for row in Ident_mat:
            b = []
            for i in row:
                b.append([i]) #Building the column matrix in the form [[a],[b],[c],[d],[e]]
            x = for_back(A, b) #Solution to the linear equation by forward-backward method
            roundedx = [] #Create rounded value of x matrix
            for i in x:
                roundedx.append(round(i,3)) #Round matrix and append to roundedx
            A_inv.append(roundedx) #Append rounded solution of x to Inverse Matrix
        A_inverse_fin = transpose(A_inv)
    else:
        LU(A)        
        for row in Ident_mat:
            b = []
            for i in row:
                b.append([i]) #Building the column matrix in the form [[a],[b],[c],[d],[e]]
            x = for_back(A, b) #Solution to the linear equation by forward-backward method
            roundedx = [] #Create rounded value of x matrix
            for i in x:
                roundedx.append(round(i,3)) #Round matrix and append to roundedx
            A_inv.append(roundedx) #Append rounded solution of x to Inverse Matrix
        A_inverse_fin = transpose(A_inv)
    return A_inverse_fin

#=======================================================================================================================

#Construction of augmented matrix
def aug_matr(A,b):
    n = len(A)
    aug_matrix = []
    for i in range(n):
        row = A[i][:]
        row.append(b[i][0])
        aug_matrix.append(row)
    return aug_matrix    

#Gauss-Jordan Implementation        
def gaussjordan(A):
    
    copy = [row[:] for row in A]
    greatest_pivot = 0
    n = len(A)
   
    #bringing the largest first entry row to top
    for i in range(1,n):
        if abs(A[i][0]) > abs(A[greatest_pivot][0]):
            greatest_pivot = i
    A[0] = copy[greatest_pivot]
    A[greatest_pivot] = copy[0]
    
    #Setting pivot of each row to 1 and all the elements below to zero
    for i in range(n):
        pivot = A[i][i] #defining pivot
        for j in range(n+1):
            A[i][j] = A[i][j]/pivot #normalising pivot
        for k in range(i+1,n):
            factor = A[k][i] 
            for l in range(i,n+1):
                A[k][l] -= factor*A[i][l] #multiplication and subtraction from row below
   
    #Setting all elements above pivot to zero
    for i in range(n-1,-1,-1):
        for k in range(i-1,-1,-1):
            factor = A[k][i]
            for l in range(i,n+1):
                A[k][l] -= factor*A[i][l]
    
    return A

#=======================================================================================================================

#LU Decomposition using Doolittle Method
def LU_old(A): #Doolittle method
    #check if a00 != 0
    if A[0][0] == 0:
        nonzero = 0
        while A[nonzero][0] == 0:
            nonzero += 1
        A[0], A[nonzero] = A[nonzero], A[0]

    for i in range(len(A)):
        #Finding the elements of u
        for j in range(i+1):
            lu_sum = 0  
            for k in range(j):
                lu_sum  += A[j][k]*A[k][i] #sum (l_{ik}*u_{kj})
            A[j][i] -= lu_sum #update terms of A with term of u
    
        #Finding elements of l
        for j in range(i+1,len(A)):
            lu_sum = 0
            for k in range(i):
                lu_sum += A[j][k]*A[k][i] #sum (l_{ik}*u_{kj})
            A[j][i] -= lu_sum 
            A[j][i] /= A[i][i] #update terms of A with term of l
    return A        

def LU(A): #Doolittle method
    #check if a00 != 0
    if A[0][0] == 0:
        nonzero = 0
        while A[nonzero][0] == 0:
            nonzero += 1
        A[0], A[nonzero] = A[nonzero], A[0]
        
    n = len(A)
    #LU implementation
    for j in range(n):
        for i in range(1,n):
            
            if i <= j:
                lu_sum = 0
                
                for k in range(i):
                    lu_sum += A[i][k]*A[k][j]
                A[i][j] -= lu_sum    
            
            elif i>j:
                lu_sum = 0  
                
                for k in range(j):
                    lu_sum  += A[i][k]*A[k][j] #sum (l_{ik}*u_{kj})
                A[i][j] -= lu_sum 
                A[i][j] /= A[j][j]
    
    return A

#=======================================================================================================================

def check_sym(A):
    n = len(A)
    symmetric = True

    for i in range(n):
        for j in range(n):
            if A[i][j] != A[j][i]:
                symmetric = False
                break
        if symmetric is False:
            break

    return symmetric

def cholesky(A):
    n = len(A)
    symmetric = check_sym(A)
    if symmetric is False:
        raise ValueError("Matrix is not symmetric")
    for i in range(0,n):
        for j in range(i,n):
            if j == i:
                sum_chol = 0
                for k in range(0,i):
                    sum_chol += (A[i][k])**2
                chol_term = A[i][i] - sum_chol
                A[i][i] = sqrt(chol_term)
            else:
                chol_sum = 0
                for k in range(0,i):
                    chol_sum += A[i][k]*A[k][j]
                chol_term = A[i][j] - chol_sum
                A[i][j] = chol_term/A[i][i]
                A[j][i] = A[i][j]
    return A

#=======================================================================================================================

#Forward-Backward Substitution
def for_back(A,b):
    n = len(A)
    symmetric = check_sym(A)
    #Forward 
    y = []
    for i in range(0,n):
        fwd_sum = 0
        for j in range(0,i):
            fwd_sum += (A[i][j])*(y[j])
        if symmetric is False:
            y_i = (b[i][0] - fwd_sum)
        else:
            y_i = (b[i][0] - fwd_sum)/A[i][i]
        y.append(y_i)
        
    #Backward 
    x = [0 for i in range(n)]
    for i in range(n-1,-1,-1):
        backward_sum = 0
        for j in range(i+1,n):
            backward_sum += (A[i][j])*(x[j])
        x_i = (y[i] - backward_sum)/(A[i][i])
        x[i] = (x_i)
    return x 

#=======================================================================================================================        

#Jacobi Method
def jacobi(A, b, conv, max_iter):
    n = len(A)
    #Check diagonal elements:
    for i in range(n):
        if A[i][i] == 0:
            print(f"Diagonal element is zero in matrix at {i}th position")
            return None
    converged = False
    x = [0.0 for i in range(n)]
    x_new = [0.0 for i in range(n)]
    iteration = 0
    while converged is False:
        while iteration < max_iter:
            for i in range(n):
                summation = 0.0
                for j in range(n):
                    if j != i:
                        summation += A[i][j] * x[j]
                x_new[i] = (b[i][0] - summation) / A[i][i]
            tol = 0.0
            iteration += 1
            for i in range(n):
                tol += (x_new[i] - x[i]) ** 2
            if math.sqrt(tol) < conv:
                converged = True
                return x_new, iteration, math.sqrt(tol)
            x = x_new[:]
    if math.sqrt(tol) > conv and iteration == max_iter:
        print('Unable to Converge')
        return x, iteration, math.sqrt(tol)
    else:
        print(f'Iterations = {iteration}, final tolerance = {math.sqrt(tol)}')
        return x, iteration, math.sqrt(tol)

def gauss_siedel(A,b,conv_crit,max_iter):
    n = len(A)
    for i in range(n):
        if A[i][i] == 0:
            print(f"Diagonal element is zero in matrix at {i}th position")
            break  
    x = [0 for i in range(n)]
    iteration = 0
    tolerance = 100
    while iteration < max_iter and tolerance > conv_crit:
        tol_sum = 0
        for i in range(n):
            sum_iter = 0
            for j in range(n):
                if j != i:
                    sum_iter +=  A[i][j]*x[j]
            x_old = x[i]
            x[i] = (b[i][0] - sum_iter)/A[i][i]
            tol_sum += (x[i] - x_old)**2
        tolerance = math.sqrt(tol_sum)
        iteration += 1
    if tolerance > conv_crit and iteration == max_iter:
        print('Maximum iterations reached')
        return x, iteration, tolerance
    else:
        return x, iteration, tolerance
            
def SOR(A,b,conv_crit,max_iter,w):
    n = len(A)
    for i in range(n):
        if A[i][i] == 0:
            print(f"Diagonal element is zero in matrix at {i}th position")
            return None  
    x = [0 for i in range(n)]
    iteration = 0
    tolerance = 100
    while iteration < max_iter and tolerance > conv_crit:    
        tol_sum = 0
        for i in range(n):
            sum_iter = 0
            for j in range(n):
                if j != i:
                    sum_iter +=  A[i][j]*x[j]
            x_old = x[i]
            x[i] = (1-w)*x_old + w*(b[i][0] - sum_iter)/A[i][i]
            tol_sum += (x[i] - x_old)**2
        tolerance = math.sqrt(tol_sum)
        iteration += 1
    if iteration >= max_iter and tolerance > conv_crit:
        print('Maximum iterations reached')
        return x, iteration, tolerance
    else:
        return x, iteration, tolerance

#=======================================================================================================================

 #Bracketing function   
def bracketing(f, a, b):
    while f(a) * f(b) > 0:
        if abs(f(a)) < abs(f(b)):
            a = a - 0.3 * (b - a)
        else:
            b = b + 0.3 * (b - a)
    return a,b

#Bisection Function
def bisection(f,a,b,tol_x,tol_y):
    iteration =0
    x,y = bracketing(f,a,b)
    while not ((abs(f(x)) < tol_y or abs(f(y)) < tol_y) 
           and abs(y - x) < tol_x): #Condition to check for both f(x), f(y) and |b-a|
        c = (x+y)/2
        if f(c)*f(a)<0:
            x,y = x,c
        elif f(c)*f(b)<0:
            x,y = c,y
        iteration +=1
    smaller = x
    if abs(f(y)) < abs(f(x)):
        smaller = y #To return the smallest value of f(x) or f(y), i.e. value closer to the root
    return smaller, f(smaller), iteration 

#=======================================================================================================================

#Regula-Falsi
def regula(f,a,b,tol_x,tol_y):
    x,y = bracketing(f,a,b)
    iteration = 0
    c_new = a
    c_old = b
    while not ((abs(f(x)) < tol_y or abs(f(y)) < tol_y) 
           and abs(c_new-c_old)<tol_x): #Condition to check for both f(x), f(y) and |cn - c(n-1)|
        c_old = c_new
        c_new = y - (y-x)*f(y)/(f(y)-f(x))
        if f(x)*f(c_new) < 0:
            y = c_new
        elif f(y)*f(c_new) <0:
            x = c_new
        iteration += 1
    smaller = x
    if abs(f(y)) < abs(f(x)):
        smaller = y
    return smaller, f(smaller), iteration

#=======================================================================================================================

#Fixed point method
def fixed_point(g,x_guess,tol_x,tol_y):
    x_old = 0
    x_new = x_guess
    iteration = 0
    while not (abs(g(x_new)) < tol_y or abs(x_new - x_old) < tol_x): #Whenever one condition satisfied
        x_old = x_new
        x_new = g(x_new)
        iteration +=1 
    return x_new, iteration

#Fixed-Point Method for n variable equations
def norm(x1,x2 = None): #Define norm as a function
    if x2 is None:
        x2 = [0 for i in range(len(x1))]
    norm_factor = 0
    for i in range(len(x1)):
        norm_factor += (x1[i] - x2[i])**2
    return norm_factor
def n_fixed_point(tol, *args): 
    n = len(args)//2 #Equal number of g's and initial x's passed in argument
    g = args[:n] #Separate all g's as a list
    x_guess = list(args[n:]) #Separate all x_guess's as a list
    x_new = x_guess
    x_old = [0 for i in range(len(x_new))]
    iteration = 0
    while not (norm(x_new,x_old)/norm(x_new)) < tol:
        iteration +=1
        x_old = x_new[:] #Copy of x_new
        for i in range(len(x_old)):
            x_new[i] = g[i](*x_old) #Update x_new
    return x_new, iteration

#=======================================================================================================================

#Newton Raphson
def f_deriv(f,x, h = 0.0001): #Defining derivative as a callable function
    return (f(x + h) - f(x-h))/(2*h)
def newton_raphson(f,x_0,tol_x,tol_y):
    x_new = x_0
    x_old = 0
    iteration = 0
    while not (abs(f(x_new)) < tol_y and abs(x_new - x_old) < tol_x):
        x_old = x_new
        x_new = x_old - f(x_old)/f_deriv(f,x_old)
        iteration += 1
    return x_new, f(x_new), iteration

#=======================================================================================================================

#Laguerre Method
def val_at_x (f,x): #Define f(x) for assumed x
    n = len(f)
    value = 0
    for i in range(n):
        value += f[i]*x**(n-1-i) #Sum over entire list
    return value

def derivative_laguerre(f): #Compute derivative by coefficients
    f_der = []
    n = len(f) - 1
    for i in range(n):
        f_der.append((n-i)*f[i]) #Computing derivative list elements
    return f_der

def root_find(f,x,tol = 1e-6): #Find root using guess value, tolerance initialized to 10^(-6)
    x_init = 0 
    x_fin = x
    while abs(x_fin - x_init) > tol:
        if val_at_x(f, x_fin) < tol: #break if f is less that tolerance, even if |x_k+1 -x_k| has not converged
            break
        else:
            n = len(f)-1
            x_init = x_fin
            G = val_at_x(derivative_laguerre(f), x_init)/val_at_x(f, x_init)
            H = G**2 - val_at_x(derivative_laguerre(derivative_laguerre(f)), x_init)/val_at_x(f, x_init)
            denom = G + math.sqrt((n-1)*(n*H - G**2)) 
            if abs(G + math.sqrt((n-1)*(n*H - G**2))) < abs(G - math.sqrt((n-1)*(n*H - G**2))): #Check for maximum absolute value
                denom = G - math.sqrt((n-1)*(n*H - G**2))
            a = n/denom
            x_fin = x_init - a
    return x_fin

def deflate(f,root): #Deflation
    Q = [f[0]] #Set first element of Q to first element of f
    for i in range(1, len(f)):
        Q.append(f[i] + root*Q[i - 1])
    return Q[:-1] #Remove the remainder = 0

def laguerre(f_init,x): #Implementation of algorithm
    root_list = []
    f = f_init
    while len(f) > 2: #Repeat until f is of the form ax + b (when len(f) == 2)
        root = root_find(f, x)
        root_list.append(root)
        f = deflate(f, root)
    root_list.append(-f[1]/f[0]) #Add the last root for when f = [a,b] which means ax + b = 0 by setting x = -b/a
    return root_list

#=======================================================================================================================

#Midpoint Integration
def integ_midpoint(f,a,b,n):
    h = (b-a)/n
    integral = 0
    for i in range (1,n+1):
        midpoint = ((a+i*h)+(a+(i-1)*h))/2
        val = f(midpoint)
        integral += val*h
    return integral

#Trapezoidal Integration
def integ_trap(f,a,b,n):
    h = (b-a)/n
    integral = 0
    for i in range(1,n+1):
        val = f(a+i*h) + f(a+(i-1)*h)
        integral += val*h/2
    return integral

#Simpson Integration
def integ_simpson(a,b,f,N):
    h = (b-a)/N
    integral = 0
    for i in range(1,N,2):
        x_behind = a + (i-1)*h
        x_current = a + i*h
        x_ahead = a + (i+1)*h
        integral  += f(x_behind) + 4*f(x_current) + f(x_ahead)
    return h*integral/3

#=======================================================================================================================

#Monte Carlo Integration
def integ_moncar(f,a,b,N,seed):
    integ_sum = 0
    square_sum = 0
    random = LCG(seed)
    for i in range(1,N+1):
        x = a + (b-a)*random.rannum()
        y = f(x)
        integ_sum += y
        square_sum += (y)**2
    f_integ = (b-a)*integ_sum/N
    sigma_square = (square_sum/N - (integ_sum/N)**2)
    return f_integ, math.sqrt(sigma_square)

#=======================================================================================================================

#Gaussian Quadrature
def gauss_quad(a,b,f,N):
    Legendre = {
        1: [[1], [2]],
        2: [[0.577350269, -0.577350269], [1, 1]],
        3: [[0, 0.774596669, -0.774596669 ],[0.888889, 0.555556, 0.555556]],
        4: [[0.339981044,-0.339981044, 0.861136312,-0.861136312],[0.652145, 0.652145, 0.347855, 0.347855]],
        5: [[0.0, 0.538469310, -0.538469310, 0.906179846,-0.906179846],[0.568889,0.478629,0.478629,0.236927,0.236927]]
        }
        #Values taken from https://pomax.github.io/bezierinfo/legendre-gauss.html
    Laguerre = {
        1: [[1.000],[1.000]],
        2: [[0.585786438, 3.414213562],[0.853553, 0.146447]],
        3: [[0.415774456, 2.294280360, 6.289945082],[0.711093,0.278518,0.0103893]],
        4: [[0.322547689, 1.745761101, 4.536620297, 9.395070912],[0.603154,0.357419,0.0388879,0.000539295]],
        5: [[0.26356032, 1.413403059, 3.596425771, 7.085810006, 12.640800844],[0.521756,0.398667,0.0759424,0.00361176,0.00002337]]
        }
        #Values taken from Handbook of mathematical functions with formulas, graphs, and mathematical tables by Abramowitz, Milton (editor); Stegun, Irena A. (editor)
    if b == math.inf: #Checking whether laguerre method is required
        roots = Laguerre[N][0] #Access from dictionary the roots and weights for N
        weights = Laguerre[N][1]
    elif b == 1:  #Checking whether Legendre method is required
        roots = Legendre[N][0]
        weights = Legendre[N][1]#Access from dictionary the roots and weights for N
    integ = 0
    for i in range(len(roots)):
        integ += f(roots[i])*weights[i]
    return integ #OUTPUT

#=======================================================================================================================

def fwdEuler(f,a,b,y0,h):
    y = []
    x = []
    y_n = y0
    x_n = a
    while x_n <= b:
        x.append(x_n)
        y.append(y_n)
        y_n = y_n + h*f(y_n,x_n)
        x_n += h
    return x, y

def f_deriv_nreuler(f,x, h = 0.01): #Defining derivative as a callable function
    return (f(x + h) - f(x-h))/(2*h)

def bwdEuler(f,a,b,y0,h):
    y = []
    x = []
    y_n = y0
    x_n = a
    while x_n <= b:
        x.append(x_n)
        y.append(y_n)
        x_n += h
        def euler_func(y_new):
            return y_new - y_n - h*f(y_new,x_n)
        y_fin = y_n
        y_init = 0
        while not (abs(euler_func(y_fin)) < 1E-4 and abs(y_fin - y_init) < 1E-4):
            y_init = y_fin
            y_fin = y_init - euler_func(y_init)/f_deriv_nreuler(euler_func,y_init)
        y_n = y_fin        
    return x, y

def predic_correc(f,a,b,y0,h):
    y = []
    x = []
    y_n = y0
    x_n = a
    while x_n <= b:
        x.append(x_n)
        y.append(y_n)
        slope1 = h*f(y_n,x_n) 
        y_p = y_n + slope1
        slope2 = h*f(y_p,(x_n + h))
        y_n = y_n + (slope1+slope2)/2
        x_n += h
    return x,y

#=======================================================================================================================

def rk4(f,a,b,y0,h,z0 = None, f2 = None):
    if f2 is None:
        x = []
        y = []
        x_n = a
        y_n = y0
        while x_n <= b:
            x.append(x_n)
            y.append(y_n)
            k1 = h*f(y_n, x_n)
            k2 = h*f(y_n + k1/2, x_n + h/2)
            k3 = h*f(y_n + k2/2, x_n + h/2)
            k4 = h*f(y_n + k3, x_n + h)
            y_n = y_n + (k1 + 2*k2 + 2*k3 + k4)/6
            x_n += h
        return x, y
    else:
        x = []
        y = []
        z = []
        x_n = a
        y_n = y0
        z_n = z0
        while x_n <= b:
            x.append(x_n)
            y.append(y_n)
            z.append(z_n)
            k1y = h*f(y_n,z_n,x_n)
            k1z = h*f2(y_n,z_n,x_n)
            k2y = h*f(y_n + k1y/2,z_n + k1z/2,x_n + h/2)
            k2z = h*f2(y_n + k1y/2, z_n + k1z/2,x_n + h/2)
            k3y = h*f(y_n + k2y/2,z_n + k2z/2,x_n + h/2)
            k3z = h*f2(y_n + k2y/2, z_n + k2z/2,x_n + h/2)            
            k4y = h*f(y_n + k3y, z_n + k3z, x_n + h)
            k4z = h*f2(y_n + k3y, z_n + k3z, x_n + h)
            y_n += (k1y + 2*k2y + 2*k3y + k4y)/6
            z_n += (k1z + 2*k2z + 2*k3z + k4z)/6
            x_n += h
        return x, y, z

#=======================================================================================================================

def PowIt(A,tol = 0.000001):
    p = LCG(12354)
    n = len(A)
    idenmat = [[0 for i in range(n)] for j in range(n)]
    for i in range(n):
        idenmat[i][i] = 1
    x0 = []
    for i in range(n):
        x = p.rannum()
        if x > 0.5:
            x0.append([1])
        else:
            x0.append([-1])
    x0[0][0] = 9
    xk = []
    xk_1 = copy.deepcopy(x0)
    y = [[1 for i in range(n)]]
    lambdak = None
    lambdak1 = 0
    k = 0
    while len(xk) == 0 or abs(lambdak1 - lambdak) > tol:
        k = k+1
        xk = xk_1
        xk_1 = multiply_matrix(A, xk)
        lambdak = lambdak1
        num = multiply_matrix(y, xk_1)
        denom = multiply_matrix(y, xk)
        lambdak1 = num[0][0]/denom[0][0]

    v1_coeff = copy.deepcopy(idenmat)
    for i in range(k):
        v1_coeff = multiply_matrix(v1_coeff, A)
    v1 = multiply_matrix(v1_coeff, x0)
    norm = 0
    for i in v1:
        norm += i[0]*i[0]
    for i in v1:
        i[0] = i[0]/math.sqrt(norm)
    return k, lambdak1, v1

#=======================================================================================================================

def interpol_lagrange(x,y,x_val):
    n = len(x)
    sum_in = 0
    for i in range(n):
        prod_in = 1
        for k in range(n):
            if k != i:
                prod_in = prod_in*((x_val-x[k])/(x[i]-x[k]))
        sum_in += y[i]*prod_in
    return sum_in

def lin_reg(x,y, sigma = []):
    n = len(x)
    if len(sigma) == 0:
        sigma = [1 for i in range(n)]
    S = 0
    Sx = 0
    Sy = 0
    Sxy = 0
    Sx2 = 0
    Sy2 = 0
    for i in range(n):
        S2 = (sigma[i]*sigma[i])
        S += S2
        Sx += x[i]/S2
        Sy += y[i]/S2
        Sxy += (x[i]*y[i])/S2
        Sx2 += (x[i]*x[i])/S2
        Sy2 += (y[i]*y[i])/S2
    Delta = S*Sx2-Sx*Sx
    intercept = (Sx2*Sy - Sx*Sxy)/Delta
    error_intercept = math.sqrt(Sx2/Delta)
    slope = (Sxy*S - Sx*Sy)/Delta
    error_slope = math.sqrt(S/Delta)
    r2 = Sxy*Sxy/(Sx2*Sy2)
    return intercept, error_intercept, slope, error_slope, r2

def polyreg_hankel(x,y,n):
    dim = n + 1 #Dimension of matrix = order of polynomial + 1
    hank_mat = [[0 for i in range(dim)] for j in range(dim)] #Initialize a matrix of dim x dim
    for i in range(0,dim):
        for j in range(0,dim):
            sum_hank = 0
            for k in x:
                sum_hank += k**(i+j)
            hank_mat[i][j] = sum_hank  
    return hank_mat

def polyreg_y(x,y,n):
    m = len(x)
    dim = n+1
    y_mat = [[0] for i in range(dim)]
    for i in range(dim):
        sum_y = 0
        for k in range(m):
            sum_y += y[k]*(x[k]**i)
        y_mat[i][0] = sum_y
    return y_mat

def poly_modifiedCheby_hankel(x,y,n):
    
    modified_Cheby = [[1],[-1,2],[1,-8,8],[-1,18,-48,32]]
    dim = n + 1
    
    hank_mat = [[0 for i in range(dim)] for j in range(dim)]
    
    for i in range(dim):
        phi_i_coeff = modified_Cheby[i]
        for j in range(dim):
            phi_j_coeff = modified_Cheby[j]
            hank_sum = 0
            for k in x:
                phi_i_x = 0
                for a in range(len(phi_i_coeff)): #calculating phi_i(x)
                    phi_i_x += phi_i_coeff[a]*(k**a)
                phi_j_x = 0
                for a in range(len(phi_j_coeff)): #calculating phi_j(x)
                    phi_j_x += phi_j_coeff[a]*(k**a)
                hank_sum += phi_i_x*phi_j_x
            hank_mat[i][j] = hank_sum
    return hank_mat

def polyreg_modifiedCheby_y(x,y,n):
    dim = n+1
    m = len(x)
    modified_Cheby = [[1],[-1,2],[1,-8,8],[-1,18,-48,32]]
    y_mat = [[0] for i in range(dim)]
    for i in range(dim):
        phi_i_coeff = modified_Cheby[i]
        sum_y = 0
        for k in range(m):
            phi_i_x = 0
            for a in range(len(phi_i_coeff)):
                phi_i_x += phi_i_coeff[a]*(x[k]**a)
            sum_y += y[k]*phi_i_x
        y_mat[i][0] = sum_y
    return y_mat      

def generate_legendre(n):
    legendre=[[1]]
    if n==0:
        return legendre
    legendre.append([0,1])
    for k in range(1,n):
        term1=[0]+legendre[k]
        term2=legendre[k-1]
        next_poly=[0 for i in range(max(len(term1),len(term2)))]
        for i in range(len(term1)):
            next_poly[i]+=((2*k+1)/(k+1))*term1[i]
        for i in range(len(term2)):
            next_poly[i]-=(k/(k+1))*term2[i]
        legendre.append(next_poly)
    return legendre

def generate_chebyshev(n):
    chebyshev=[[1]]
    if n==0:
        return chebyshev
    chebyshev.append([0,1])
    for k in range(1,n):
        term1=[0]+chebyshev[k]
        term2=chebyshev[k-1]
        next_poly=[0 for i in range(max(len(term1),len(term2)))]
        for i in range(len(term1)):
            next_poly[i]+=2*term1[i]
        for i in range(len(term2)):
            next_poly[i]-=term2[i]
        chebyshev.append(next_poly)
    return chebyshev

def polyreg_legendre_Hankel(x,y,n):
    dim=n+1
    a=min(x)
    b=max(x)
    if a < (-1) or b>1:
        x_scaled=[2*(x[i]-a)/(b-a)-1 for i in range(len(x))]
    else: 
        x_scaled = x
    legendre=generate_legendre(n)
    hank_mat=[[0 for i in range(dim)] for j in range(dim)]
    for i in range(dim):
        phi_i_coeff=legendre[i]
        for j in range(dim):
            phi_j_coeff=legendre[j]
            hank_sum=0
            for k in range(len(x)):
                phi_i_x=0
                phi_j_x=0
                for m in range(len(phi_i_coeff)):
                    phi_i_x+=phi_i_coeff[m]*(x_scaled[k]**m)
                for m in range(len(phi_j_coeff)):
                    phi_j_x+=phi_j_coeff[m]*(x_scaled[k]**m)
                hank_sum+=phi_i_x*phi_j_x
            hank_mat[i][j]=hank_sum
    return hank_mat

def polyreg_legendre_y(x,y,n):
    dim=n+1
    a=min(x)
    b=max(x)
    if a < (-1) or b>1:
        x_scaled=[2*(x[i]-a)/(b-a)-1 for i in range(len(x))]
    else:
        x_scaled = x
    legendre=generate_legendre(n)
    y_mat=[[0] for i in range(dim)]
    for i in range(dim):
        phi_i_coeff=legendre[i]
        sum_y=0
        for k in range(len(x)):
            phi_i_x=0
            for m in range(len(phi_i_coeff)):
                phi_i_x+=phi_i_coeff[m]*(x_scaled[k]**m)
            sum_y+=y[k]*phi_i_x
        y_mat[i][0]=sum_y
    return y_mat

def polyreg_chebyshev_Hankel(x,y,n):
    dim=n+1
    a=min(x)
    b=max(x)
    if a < (-1) or b>1:
        x_scaled=[2*(x[i]-a)/(b-a)-1 for i in range(len(x))]
    else:
        x_scaled = x
    chebyshev=generate_chebyshev(n)
    hank_mat=[[0 for i in range(dim)] for j in range(dim)]
    for i in range(dim):
        phi_i_coeff=chebyshev[i]
        for j in range(dim):
            phi_j_coeff=chebyshev[j]
            hank_sum=0
            for k in range(len(x)):
                phi_i_x=0
                phi_j_x=0
                for m in range(len(phi_i_coeff)):
                    phi_i_x+=phi_i_coeff[m]*(x_scaled[k]**m)
                for m in range(len(phi_j_coeff)):
                    phi_j_x+=phi_j_coeff[m]*(x_scaled[k]**m)
                hank_sum+=phi_i_x*phi_j_x
            hank_mat[i][j]=hank_sum
    return hank_mat

def polyreg_chebyshev_y(x,y,n):
    dim=n+1
    a=min(x)
    b=max(x)
    if a < (-1) or b>1:
        x_scaled=[2*(x[i]-a)/(b-a)-1 for i in range(len(x))]
    else:
        x_scaled = x
    chebyshev=generate_chebyshev(n)
    y_mat=[[0] for i in range(dim)]
    for i in range(dim):
        phi_i_coeff=chebyshev[i]
        sum_y=0
        for k in range(len(x)):
            phi_i_x=0
            for m in range(len(phi_i_coeff)):
                phi_i_x+=phi_i_coeff[m]*(x_scaled[k]**m)
            sum_y+=y[k]*phi_i_x
        y_mat[i][0]=sum_y
    return y_mat

def polyreg_coeff(hank_mat,y_mat):
    A_fin = inverse_mat(hank_mat)
    a = multiply_matrix(A_fin, y_mat)
    return a    

