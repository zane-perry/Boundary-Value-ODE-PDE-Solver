import numpy as np
import scipy as sp
import matplotlib.pyplot as plt


#Defines window of graph
left = 2.5
right = 10.5
bottom = -3
top = 3

#Defines resolution of Graph
dA = 500
dt = 100

#Code for parameterizations of boundary
'''
#CIRCLE DOMAIN
x = lambda t: np.cos(t)
y = lambda t: np.sin(t)

dx = lambda t: -np.sin(t)
dy = lambda t: np.cos(t)

ddx = lambda t: -np.cos(t)
ddy = lambda t: -np.sin(t)
#REQUIRES DIMENSIONS [-2,2] X [-2,2]
'''

'''
#CLOVER DOMAIN 2
x = lambda t: (np.cos(5*t) + 2) * np.cos(t)
y = lambda t: (np.cos(5*t) + 2) * np.sin(t)

dx = lambda t: -np.sin(t)*(np.cos(5*t)+2) - 5*np.sin(5*t)*np.cos(t)
dy = lambda t: np.cos(t)*(np.cos(5*t)+2) - 5*np.sin(5*t)*np.sin(t)

ddx = lambda t: 10*np.sin(t)*np.sin(5*t)-26*np.cos(5*t)*np.cos(t)-2*np.cos(t)
ddy = lambda t: -10*np.cos(t)*np.sin(5*t)-26*np.cos(5*t)*np.sin(t)-2*np.sin(t)
#REQUIRES DIMENSIONS [-3,3] X [-3,3]
'''

'''
#LITTLE GUY DOMAIN
x = lambda t: (np.cos(3*t) + 3) * np.cos(t)
y = lambda t: (np.cos(5*t) + 2) * np.sin(t)

dx = lambda t: -np.sin(t)*(np.cos(3*t)+3) - 3*np.sin(3*t)*np.cos(t)
dy = lambda t: np.cos(t)*(np.cos(5*t)+2) - 5*np.sin(5*t)*np.sin(t)

ddx = lambda t: 6*np.sin(t)*np.sin(3*t)-10*np.cos(3*t)*np.cos(t)-3*np.cos(t)
ddy = lambda t: -10*np.cos(t)*np.sin(5*t)-26*np.cos(5*t)*np.sin(t)-2*np.sin(t)
#REQUIRES DIMENSIONS [-3,4] X [-3,3]
'''



#BLOB DOMAIN
x = lambda t: (np.cos(t)+2)*(np.sin(t)+3)
y = lambda t: (np.cos(5*t) + 2) * np.sin(t)

dx = lambda t: np.cos(t)*(np.cos(t) + 2) - np.sin(t)*(np.sin(t)+3)
dy = lambda t: np.cos(t)*(np.cos(5*t)+2) - 5*np.sin(5*t)*np.sin(t)

ddx = lambda t: -2*np.sin(t)-(4*np.sin(t) + 3)*np.cos(t)
ddy = lambda t: -10*np.cos(t)*np.sin(5*t)-26*np.cos(5*t)*np.sin(t)-2*np.sin(t)
#REQUIRES DIMENSIONS [2.5,10.5] X [-3,3]


#Exact solution
f = lambda point: (-1/(2*np.pi))*np.log(np.linalg.norm(point - np.array([2,3])))



def driver():

    plotBoundary()
    plotDomainTrap()
    plotDomainGauss()
    



#Evaluates the solution at a specified point
def evalSolution(xi,sigma,nodes,weights,N):

    ny1 = dy(nodes)
    ny2 = -1*dx(nodes)
    speed = np.sqrt(ny1**2 + ny2**2)
    ny1 = ny1 / speed
    ny2 = ny2 / speed

    diff1 = xi[0] - x(nodes)
    diff2 = xi[1] - y(nodes)

    numerator = (ny1*diff1) + (ny2*diff2)
    denominator = 2*np.pi*(diff1**2 + diff2**2)

    a = numerator / denominator * speed * sigma * weights

    return sum(a)



#Sets up and solves the system for the density function
def solveDensity(f,nodes,weights,N):

    
    D = np.zeros([N,N])
    g = np.zeros(N)

    
    for i in range(N):
        s = nodes[i]
        ny1 = dy(nodes)
        ny2 = -1*dx(nodes)
        speed = np.sqrt(ny1**2 + ny2**2)
        ny1 = ny1 / speed
        ny2 = ny2 / speed

        diff1 = x(s) - x(nodes)
        diff2 = y(s) - y(nodes)

        numerator = (ny1*diff1) + (ny2*diff2)
        denominator = 2*np.pi*(diff1**2 + diff2**2)

        a = numerator / denominator * speed * weights

        D[i,:] = a
        D[i,i] = ((dy(s) * ddx(s)) - (dx(s) * ddy(s))) / (4 * np.pi * (np.linalg.norm([dx(s),dy(s)]) ** 3)) * speed[i] * weights[i]
        g[i] = f(np.array([x(nodes[i]),y(nodes[i])]))
    


    A = (-1/2 * np.eye(N)) + D

    sigma = np.linalg.solve(A,g)

    return sigma

#Returns the nodes and weights for Trapezoidal
def makeTrapNodes(N):

    nodes = np.linspace(0,2*np.pi,N)
    weights = 2*np.pi/N * np.ones(N)

    return nodes, weights

#Returns the nodes and weights for Gauss-Legendre
def makeGaussNodes(panels,num):

    nodes = np.array([])
    weights = np.array([])
    step = 2*np.pi / panels
    a = 0
    b = step

    for i in range(panels):

        localNodes, localWeights = sp.special.roots_legendre(num)

        localNodes = (localNodes * ((b-a) / 2)) + ((a+b) / 2)
        localWeights = localWeights * ((b-a)/2)

        nodes = np.append(nodes, localNodes)
        weights = np.append(weights, localWeights)

        a += step
        b += step

    return nodes, weights

#Plots the boundary specified
def plotBoundary():

    t = np.linspace(0,2*np.pi, dt)
    xt = np.zeros(dt)
    yt = np.zeros(dt)

    for i in range(dt):
        xt[i] = x(t[i])
        yt[i]  = y(t[i])


    plt.plot(xt,yt, color='red')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.title('Boundary Shape')
    plt.show()



#Makes the error plot for a generalized quadrature rule
def makePlot(f,sigma,nodes, weights, N, method):

    t = np.linspace(0,2*np.pi, dt)
    xvals = np.linspace(left,right,dA)
    yvals = np.linspace(bottom,top,dA)

    errors = np.zeros([dA,dA])

    for i in range(dA):
        for j in range(dA):

            point = np.array([xvals[i],yvals[j]])
            uex = f(point)
            uapp = evalSolution(point, sigma, nodes, weights, N)
            err = abs(uex - uapp)

            errors[i][j] = err if not err == 0 else np.finfo(np.float64).eps

    xt = np.zeros(dt)
    yt = np.zeros(dt)

    for i in range(dt):
        xt[i] = x(t[i])
        yt[i]  = y(t[i])
    
    
    plt.imshow(np.transpose(errors), norm='log',extent=(left,right,bottom,top),origin='lower',cmap='jet')
    plt.colorbar()
    plt.plot(xt,yt, color='black')
    plt.xlabel('x')
    plt.ylabel('y')
    if method == 'Trapezoidal':
        plt.title('Error of Trapezoidal Approximation')
    if method == 'Gauss-Legendre':
        plt.title('Error of Gauss-Legendre Approximation')
    plt.show()



#Makes the error plot for Trapezoidal
def plotDomainTrap():
    N = 1000
    nodes,weights = makeTrapNodes(N)

    sigma = solveDensity(f,nodes,weights,N)

    makePlot(f,sigma,nodes, weights, N, 'Trapezoidal')


#Makes the error plot for Gauss-Legendre
def plotDomainGauss():
    
    panels = 10
    num = 16
    N = panels * num
    nodes, weights = makeGaussNodes(panels,num)
    

    sigma = solveDensity(f,nodes,weights,N)

    makePlot(f,sigma,nodes, weights, N, 'Gauss-Legendre')





driver()