from math import pi
from math import sin
from math import cos
from math import log2
import matplotlib.pyplot as plot
import sympy
import numpy


# def g(s):
#     return sin(pi*s)
#
#
# def v(s):
#     return pi*cos(pi*s)


def g(s):
    return s*cos(s)


def v(s):
    return cos(s) - s*sin(s)


p = float(input('Введите параметр p: '))


def f(x, y):
    return v(x) + p*(y - g(x))**4


a, b = 0, 1
N = int(input('Введите кол-во узлов в сетке: '))


def net(m):
    h1 = 1/(m-1)
    s = [0]*m
    s[m-1] = 1
    for k in range(1, m-1):
        s[k] = s[k-1] + h1
    return s


# Метод Эйлера
def euler_method(m):
    h = 1/(m-1)
    euler = [0]*(m+1)   # массив u_i
    u = 0
    nodes = net(m)
    for i in range(0, m):
        u = u + h * f(nodes[i], u)
        euler[i+1] = u
    return euler


print('\n')
print('Метод Эйлера')
euler1 = euler_method(N)
for j in range(len(euler1)):
    print('u_' + str(j) + ' =', euler1[j])
print('\n')


# Метод Адамса
def adams_method(m):
    h = 1/(m-1)
    adams = [0]*(m+1)
    nodes = net(m)
    k1 = h*f(0, 0)
    k2 = h*f(h/2, k1/2)
    k3 = h*f(h/2, k2/2)
    k4 = h*f(h, k3)
    adams[1] = 1/6 * (k1 + 2*k2 + 2*k3 + k4)  # метод Рунге-Кутты 4-го порядка
    for i in range(0, m-1):
        adams[i+2] = adams[i+1] + h/2 * (3*f(nodes[i+1], adams[i+1]) - f(nodes[i], adams[i]))
    return adams


print('Метод Адамса')
adams1 = adams_method(N)
for j in range(len(adams1)):
    print('u_' + str(j) + ' =', adams1[j])
print('\n')


# Графики для конкретной сетки
plot.title('График точного решения и решения методом Эйлера')
plot.xlabel('x_axis')
plot.ylabel('y_axis')
nodes1 = net(N)
x_axis = numpy.linspace(a, b, 1000*N)
y_axis = [g(x_axis[i]) for i in range(len(x_axis))]
plot.plot(x_axis, y_axis, color='red', linestyle='-', label='График функции')
plot.plot(nodes1, euler1[:N], color='blue', linestyle='-', label='Приближенное решение')
plot.legend(loc='best')
plot.show()

plot.title('График точного решения и решения методом Адамса')
plot.xlabel('x_axis')
plot.ylabel('y_axis')
plot.plot(x_axis, y_axis, color='red', linestyle='-', label='График функции')
plot.plot(nodes1, adams1[:N], color='blue', linestyle='-', label='Приближенное решение')
plot.legend(loc='best')
plot.show()


# Графики для разных сеток и погрешность
count = [6, 11, 21, 41, 81, 161]
n = 0
euler_global = [0]*6
adams_global = [0]*6
for j in count:
    nodes2 = net(j)
    h3 = 1/(j-1)
    euler2 = euler_method(j)
    adams2 = adams_method(j)
    euler_mist = [0]*j
    adams_mist = [0]*j
    for i in range(j):
        euler_mist[i] = abs(euler2[i] - g(nodes2[i]))
        adams_mist[i] = abs(adams2[i] - g(nodes2[i]))
    euler_global[n] = max(euler_mist)
    adams_global[n] = max(adams_mist)
    n += 1
    print('Глобальная погрешность метода Эйлера при N =', str(j) + ':', euler_global[n-1])
    print('Глобальная погрешность метода Адамса при N =', str(j) + ':', adams_global[n-1])
    print('\n')


# Вычисление порядка сходимости
print('Вычисление порядка сходимости:')
for j in range(len(euler_global)-1):
    f1 = log2(euler_global[j]/euler_global[j+1])
    f2 = log2(adams_global[j]/adams_global[j+1])
    print('Эйлер: ', f1, '  Адамс: ', f2)


plot.title('График точного решения и решения методом Эйлера')
plot.xlabel('x_axis')
plot.ylabel('y_axis')
plot.plot(x_axis, y_axis, color='red', linestyle='-', label='График функции')
nodes2 = net(5)
euler2 = euler_method(5)
plot.plot(nodes2, euler2[:5], color='blue', linestyle='-', label='5 узлов')
nodes2 = net(10)
euler2 = euler_method(10)
plot.plot(nodes2, euler2[:10], color='green', linestyle='-', label='10 узлов')
nodes2 = net(20)
euler2 = euler_method(20)
plot.plot(nodes2, euler2[:20], color='yellow', linestyle='-', label='20 узлов')
nodes2 = net(50)
euler2 = euler_method(50)
plot.plot(nodes2, euler2[:50], color='black', linestyle='-', label='50 узлов')
plot.legend(loc='best')
plot.show()

plot.title('График точного решения и решения методом Адамса')
plot.xlabel('x_axis')
plot.ylabel('y_axis')
plot.plot(x_axis, y_axis, color='red', linestyle='-', label='График функции')
nodes2 = net(5)
adams2 = adams_method(5)
plot.plot(nodes2, adams2[:5], color='blue', linestyle='-', label='5 узлов')
nodes2 = net(10)
adams2 = adams_method(10)
plot.plot(nodes2, adams2[:10], color='green', linestyle='-', label='10 узлов')
nodes2 = net(20)
adams2 = adams_method(20)
plot.plot(nodes2, adams2[:20], color='yellow', linestyle='-', label='20 узлов')
nodes2 = net(50)
adams2 = adams_method(50)
plot.plot(nodes2, adams2[:50], color='black', linestyle='-', label='50 узлов')
plot.legend(loc='best')
plot.show()
