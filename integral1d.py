import numpy as np
import matplotlib.pyplot as plt
import scipy as sp

'''
This code approximates the solution to the following BVP

(p(x)u'(x))' + q(x)u(x) = f(x)
u(a) = alpha u(b) = beta


'''

def driver():

    a = 1
    b = 2
    n = 100

    f = lambda x: 4*x**2
    u1 = lambda x: x - x**-2
    u2 = lambda x: x-8*x**-2
    pW = 21
    uh = lambda x: -(6/7)*x + (20/7)*x**-2

    x = np.linspace(a,b,n)
    
    u = x**2 - 3*x + 4*x**-2

    uapp = evalApprox(x,f,u1,u2,pW,uh,a,b)


    plt.plot(x,u,label='Actual Solution', color='orange')
    plt.title("Exact Solution")
    plt.xlabel("x")
    plt.ylabel("u(x)")
    plt.show()
    '''
    error = abs(uapp - u)

    plt.plot(x,error)
    #plt.title("Absolute Error of Trapezoidal Approximation")
    plt.title("Absolute Error of Gauss-Legendre Approximation")
    plt.xlabel("x")
    plt.ylabel("Error Magnitude")
    plt.show()
    '''


def evalApprox(x,f,u1,u2,pW,uh,a,b):

    uapp = np.zeros(x.size)

    for i in range(x.size):
        val = x[i]
        leftIntegrand = lambda s: (u1(s) * u2(val)) / pW * f(s)
        rightIntegrand = lambda s: (u1(val) * u2(s)) / pW * f(s)

        uapp[i] = quadrature(leftIntegrand,a,val) + quadrature(rightIntegrand,val,b) + uh(val)

    return uapp


def quadrature(f,a,b):

    N = 10

    #Used for Trapezoidal Rule
    nodes = np.linspace(a,b,N)
    weights = (b-a)/N * np.ones(N)
    
    #Used for Gauss-Legendre
    nodes, weights = sp.special.roots_legendre(N)
    nodes = (nodes * ((b-a) / 2)) + ((a+b) / 2)
    weights = weights * ((b-a)/2)
    
    
    
    

    return sum(f(nodes)*weights)

driver()