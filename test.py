import numpy as np
import scipy as sp
import matplotlib.pyplot as plt



def driver():

    f = lambda x: x**3 - 3*x**2 + 16*x - 2
    Fx = lambda x: 1/4*x**4 - x**3 + 8*x**2 - 2*x

    actual = Fx(2*np.pi) - Fx(0)
    



    panels = 1
    num = 2
    N = panels * num

    nodes, weights = makeGaussNodes(panels,num)

    total = 0

    for i in range(N):
        total += f(nodes[i]) * weights[i]

    err = abs(total - actual)

    print('Gaussian approxiamtion: ', total)
    print('Actual value: ', actual)
    print('Error: ', err)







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




driver()