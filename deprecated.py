import numpy as np
import scipy as sp
import matplotlib.pyplot as plt

'''
#CIRCLE DOMAIN
x = lambda t: np.cos(t)
y = lambda t: np.sin(t)

dx = lambda t: -np.sin(t)
dy = lambda t: np.cos(t)

ddx = lambda t: -np.cos(t)
ddy = lambda t: -np.sin(t)
'''

'''
#CIRCLE DOMAIN 2
x = lambda t: 1 + np.cos(t)
y = lambda t: -1 + np.sin(t)

dx = lambda t: -np.sin(t)
dy = lambda t: np.cos(t)

ddx = lambda t: -np.cos(t)
ddy = lambda t: -np.sin(t)
'''

'''
#SQUARE DOMAIN
x = lambda t: 1 if t < np.pi/2 else (1 - (4*(t-(np.pi/2))/np.pi) if t < np.pi else (-1 if t < 3/2 * np.pi else -1 + (4*(t-(3*np.pi/2))/np.pi)))
y = lambda t: -1 + (4*t/np.pi) if t < np.pi/2 else (1 if t < np.pi else (1 - (4*(t-np.pi)/np.pi) if t < 3/2 * np.pi else -1))

dx = lambda t: 0 if t < np.pi/2 else (-4 / np.pi if t < np.pi else (0 if t < 3/2 * np.pi else 4 / np.pi))
dy = lambda t: 4 / np.pi if t < np.pi/2 else (0 if t < np.pi else (-4 / np.pi if t < 3/2 * np.pi else 0))
    
ddx = lambda t: 0
ddy = lambda t: 0
'''

'''
#SQUARE DOMAIN 2
x = lambda t: 2.5 if t < np.pi/2 else (2.5 - (4*(t-(np.pi/2))/np.pi) if t < np.pi else (0.5 if t < 3/2 * np.pi else 0.5 + (4*(t-(3*np.pi/2))/np.pi)))
y = lambda t: -1 + (4*t/np.pi) if t < np.pi/2 else (1 if t < np.pi else (1 - (4*(t-np.pi)/np.pi) if t < 3/2 * np.pi else -1))

dx = lambda t: 0 if t < np.pi/2 else (-4 / np.pi if t < np.pi else (0 if t < 3/2 * np.pi else 4 / np.pi))
dy = lambda t: 4 / np.pi if t < np.pi/2 else (0 if t < np.pi else (-4 / np.pi if t < 3/2 * np.pi else 0))
    
ddx = lambda t: 0
ddy = lambda t: 0
'''
'''
#RECTANGLE DOMAIN
x = lambda t: 2 if t < np.pi/2 else (2 - (8*(t-(np.pi/2))/np.pi) if t < np.pi else (-2 if t < 3/2 * np.pi else -2 + (8*(t-(3*np.pi/2))/np.pi)))
y = lambda t: -1 + (4*t/np.pi) if t < np.pi/2 else (1 if t < np.pi else (1 - (4*(t-np.pi)/np.pi) if t < 3/2 * np.pi else -1))

dx = lambda t: 0 if t < np.pi/2 else (-8 / np.pi if t < np.pi else (0 if t < 3/2 * np.pi else 8 / np.pi))
dy = lambda t: 4 / np.pi if t < np.pi/2 else (0 if t < np.pi else (-4 / np.pi if t < 3/2 * np.pi else 0))
    
ddx = lambda t: 0
ddy = lambda t: 0
'''
'''
#CLOVER DOMAIN
x = lambda t: (np.cos(3*t) + 2) * np.cos(t)
y = lambda t: (np.cos(3*t) + 2) * np.sin(t)

dx = lambda t: -np.sin(t)*(np.cos(3*t)+2) - 3*np.sin(3*t)*np.cos(t)
dy = lambda t: np.cos(t)*(np.cos(3*t)+2) - 3*np.sin(3*t)*np.sin(t)

ddx = lambda t: 6*np.sin(t)*np.sin(3*t)-10*np.cos(3*t)*np.cos(t)-2*np.cos(t)
ddy = lambda t: -6*np.cos(t)*np.sin(3*t)-10*np.cos(3*t)*np.sin(t)-2*np.sin(t)
'''


'''
#CLOVER DOMAIN 2
x = lambda t: (np.cos(5*t) + 2) * np.cos(t)
y = lambda t: (np.cos(5*t) + 2) * np.sin(t)

dx = lambda t: -np.sin(t)*(np.cos(5*t)+2) - 5*np.sin(5*t)*np.cos(t)
dy = lambda t: np.cos(t)*(np.cos(5*t)+2) - 5*np.sin(5*t)*np.sin(t)

ddx = lambda t: 10*np.sin(t)*np.sin(5*t)-26*np.cos(5*t)*np.cos(t)-2*np.cos(t)
ddy = lambda t: -10*np.cos(t)*np.sin(5*t)-26*np.cos(5*t)*np.sin(t)-2*np.sin(t)
'''

#LITTLE GUY DOMAIN
x = lambda t: (np.cos(3*t) + 3) * np.cos(t)
y = lambda t: (np.cos(5*t) + 2) * np.sin(t)

dx = lambda t: -np.sin(t)*(np.cos(3*t)+3) - 3*np.sin(3*t)*np.cos(t)
dy = lambda t: np.cos(t)*(np.cos(5*t)+2) - 5*np.sin(5*t)*np.sin(t)

ddx = lambda t: 6*np.sin(t)*np.sin(3*t)-10*np.cos(3*t)*np.cos(t)-3*np.cos(t)
ddy = lambda t: -10*np.cos(t)*np.sin(5*t)-26*np.cos(5*t)*np.sin(t)-2*np.sin(t)





Z = lambda s: np.array([x(s),y(s)])
Zp = lambda s: np.array([dx(s),dy(s)])



def driver():


    f = lambda point: (-1/(2*np.pi))*np.log(np.linalg.norm(point - np.array([2,3])))

    xi = np.array([0,0])
    
    
    N = 1000
    nodes,weights = makeTrapNodes(N)
    
    '''
    panels = 10
    num = 16
    N = panels * num
    nodes, weights = makeGaussNodes(panels,num)
    '''
    

    sigma = solveDensity(f,nodes,weights,N)


    uapp = evalSolution(xi, sigma, nodes, weights,N)
    uex = f(xi)
    err = abs(uex-uapp)


    print('Approximation: ', uapp)
    print('Exact solution: ', uex)
    print('Error: ', err)

    makePlot(f,sigma,nodes, weights, N)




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
    
    '''
    integrand = lambda s,i: ((np.dot(unitNormal(s),(xi - Z(s)))) / (2*np.pi*(np.linalg.norm(xi - Z(s)) ** 2))) * sigma[i] * np.linalg.norm(Zp(s))

    total = 0


    atest = np.zeros(N)

    for i in range(N):

        atest[i] = integrand(nodes[i],i) * weights[i]
        total += integrand(nodes[i],i) * weights[i]

    print(atest)
    print(a)

    return total
    '''



def evalKernel(si,sj):


    if si == sj:

        numerator = (dy(si) * ddx(si)) - (dx(si) * ddy(si))
        denominator = 4 * np.pi * (np.linalg.norm([dx(si),dy(si)]) ** 3)

    else:

        diff1 = x(si) - x(sj)
        diff2 = y(si) - y(sj)

        ny1 = dy(sj)
        ny2 = -1*dx(sj)
        speed = np.sqrt(ny1**2 + ny2**2)
        ny1 = ny1 / speed
        ny2 = ny2 / speed

        numerator = ny1*diff1 + ny2*diff2

        denominator = 2 * np.pi * (diff1**2 + diff2**2)


    return numerator / denominator


def unitNormal(s):

    ny = np.array([dy(s),-dx(s)])
    ny = ny / np.linalg.norm(ny)

    return ny


def solveDensity(f,nodes,weights,N):

    
    D = np.zeros([N,N])
    g = np.zeros(N)

    '''
    for i in range(N):
        for j in range(N):
            D[i][j] = evalKernel(nodes[i],nodes[j]) * np.linalg.norm(Zp(nodes[j])) * weights[i]
        g[i] = f(np.array([x(nodes[i]),y(nodes[i])]))
    '''
    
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


def makeTrapNodes(N):

    nodes = np.linspace(0,2*np.pi,N)
    weights = 2*np.pi/N * np.ones(N)

    return nodes, weights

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



def makePlot(f,sigma,nodes, weights, N):

    dA = 500
    dt = 100

    left = -3
    right = 4
    bottom = -3
    top = 3

    t = np.linspace(0,2*np.pi, dt)
    xvals = np.linspace(left,right,dA)
    yvals = np.linspace(bottom,top,dA)

    errors = np.zeros([dA,dA])

    for i in range(dA):
        for j in range(dA):

            point = np.array([xvals[i],yvals[j]])
            uex = f(point)
            uapp = uapp = evalSolution(point, sigma, nodes, weights, N)

            errors[i][j] = abs(uex - uapp)

    xt = np.zeros(dt)
    yt = np.zeros(dt)

    for i in range(dt):
        xt[i] = x(t[i])
        yt[i]  = y(t[i])
    
    
    
    
    plt.imshow(np.transpose(errors), norm='log',extent=(left,right,bottom,top),origin='lower')
    plt.colorbar()
    plt.plot(xt,yt, color='red')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.title('Error of Approximation')
    plt.show()






driver()