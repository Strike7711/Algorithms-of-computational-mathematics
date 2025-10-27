import math
import scipy
import numpy
import sympy
from scipy import integrate
import matplotlib.pyplot as plot


def f(x):
    y = 1 / math.sqrt(1 + x**2)
    return y


def splitting(h, m, k):
    nk = k * m + 1
    hk = h / k
    nodesk = []
    a = 0
    b = 4
    nodesk.append(a)
    count = 0
    c = a
    while count != (nk - 2):
        c += hk
        nodesk.append(c)
        count += 1
    nodesk.append(b)
    return nodesk


def funk(h, k):
    valuek = []
    nodesk = splitting(h, m, k)
    for i in range(len(nodesk)):
        y = f(nodesk[i])
        valuek.append(y)
    print("Значения в узлах:")
    return valuek


x = sympy.symbols('x')

print("Введите число промежутков:")
m = int(input())
n = m+1                # n - число узлов интегрирования
h = 4 / m
print("Шаг сетки h:", h)
nodes = []
value = []
a = 0
b = 4
nodes.append(a)
value.append(f(a))
count = 0
c = a
while count != (n-2):
    c += h
    nodes.append(c)
    d = f(c)
    value.append(d)
    count += 1
nodes.append(b)
value.append(f(b))
# print("Узлы:", nodes)
# print("Значения в узлах:", value, "\n")


print("Значение неопределённого интеграла:", "ln|x + sqrt(1+x^2)|")


def integral(x):
    y = math.log(abs(x + math.sqrt(1+x**2)))
    return y


NewtLeib = integral(4) - integral(0)
print("Значение определённого интеграла по фор-ле Ньютона-Лейбница:", NewtLeib, "\n")    # в вольфраме 2.0947

print("Составные квадратурные формулы")

# Составная фор-ла прямоугольников
sumpr = 0
for i in range(0, n-1):
    s = (nodes[i] + nodes[i+1]) / 2
    r = nodes[i+1] - nodes[i]
    slog = f(s) * r
    sumpr += slog
print("Значение интеграла по составной квадратурной фор-ле прямоугольников:", sumpr)

# Составная фор-ла трапеций
sumtr = 0
for i in range(0, n-1):
    r = nodes[i+1] - nodes[i]
    s = (f(nodes[i]) + f(nodes[i+1])) / 2
    slog = s * r
    sumtr += slog
print("Значение интеграла по составной квадратурной фор-ле трапеций:", sumtr)


# Составная фор-ла Симпсона
# def Simpson(nodes, h):
#     sums = 0
#     for i in range(1, len(nodes)):
#         slog = f(nodes[i-1]) + 4 * f(nodes[i] - h/2) + f(nodes[i])
#         sums += slog
#     sums *= h/6
#     return sums

def Simpson(nodes, h):
    sums = 0
    sums += f(nodes[0]) + 4 * f(nodes[1] - h/2) + 2 * f(nodes[1])
    for i in range(2, len(nodes) - 1):
        slog = 4 * f(nodes[i] - h/2) + 2 * f(nodes[i])
        sums += slog
    sums += 4 * f(nodes[len(nodes)-1] - h/2) + f(nodes[len(nodes)-1])
    sums *= h/6
    return sums


sums = Simpson(nodes, h)
print("Значение интеграла по составной квадратурной фор-ле Симпсона:", sums)

# Метод Гаусса с двумя узлами
Gauss = 0
for i in range(1, n):
    l = (nodes[i] - nodes[i-1]) / 2
    t = (nodes[i] + nodes[i-1]) / 2
    p = (nodes[i] - nodes[i-1]) / (2 * math.sqrt(3))
    Gauss += l * (f(t-p) + f(t+p))
print("Значение интеграла по составной квадратурной фор-ле Гаусса с двумя узлами:", Gauss)


# Метод Гаусса с тремя узлами
def Gauss3(nodes):
    sumgauss = 0
    t = math.sqrt(3/5)
    for i in range(1, len(nodes)):
        x1 = (nodes[i-1] + nodes[i]) / 2 - t * (nodes[i] - nodes[i-1]) / 2
        x2 = (nodes[i-1] + nodes[i]) / 2
        x3 = (nodes[i-1] + nodes[i]) / 2 + t * (nodes[i] - nodes[i-1]) / 2
        sumgauss += (nodes[i] - nodes[i-1]) / 2 * ((5/9) * f(x1) + (8/9) * f(x2) + (5/9) * f(x3))
    return sumgauss


sumgauss = Gauss3(nodes)
print("Значение интеграла по составной квадратурной фор-ле Гаусса с тремя узлами:", sumgauss, "\n")


# Правило Рунге
h2 = h / 2
print("Шаг сетки h/2:", h2)
split2 = splitting(h, m, 2)
# print("Узлы h/2:", split2)
Sims2 = Simpson(split2, h2)
print("Значение интеграла по составной квадратурной фор-ле Симпсона (h/2):", Sims2)
Gauss3_2 = Gauss3(split2)
print("Значение интеграла по составной квадратурной фор-ле Гаусса с тремя узлами (h/2):", Gauss3_2, "\n")

h4 = h / 4
print("Шаг сетки h/4:", h4)
split4 = splitting(h, m, 4)
# print("Узлы h/4:", split4)
Sims4 = Simpson(split4, h4)
print("Значение интеграла по составной квадратурной фор-ле Симпсона (h/4):", Sims4)
Gauss3_4 = Gauss3(split4)
print("Значение интеграла по составной квадратурной фор-ле Гаусса с тремя узлами (h/4):", Gauss3_4, "\n")

# print("Гаусс h/2 - Гаусс:", Gauss3_2 - sumgauss)

SimpsonRungeP = math.log2(abs((Sims2 - sums) / (Sims4 - Sims2)))
print("Порядок точности формулы Симпсона по правилу Рунге:", SimpsonRungeP)
GaussRungeP = math.log2(abs((Gauss3_2 - sumgauss) / (Gauss3_4 - Gauss3_2)))
print("Порядок точности формулы Гаусса по трем узлам по правилу Рунге:", GaussRungeP, "\n")


# Порядок точности
S = math.log2(abs((NewtLeib - sums) / (NewtLeib - Sims2)))
print("Порядок точности формулы Симпсона:", S)
# print("N - G", NewtLeib - Gauss3_2)
# print("N - s", NewtLeib - sumgauss)
# print(abs((NewtLeib - sumgauss) / (NewtLeib - Gauss3_2)))
G = math.log2(abs((NewtLeib - sumgauss) / (NewtLeib - Gauss3_2)))
print("Порядок точности формулы Гаусса по трем узлам:", G)

# print("Гаусс h/2 - Гаусс:", Gauss3_2 - sumgauss)
# print("Гаусс h/4 - Гаусс h/2:", Gauss3_4 - Gauss3_2)


# График погрешности
x_axis = []
y_axis = []  # Симпсон
z_axis = []  # Гаусс
for i in range(1, 13):
    w = 2**i
    # w = i
    x_axis.append(w)
    # n = w+1
    h = 4 / w
    # print("h =", h)
    nnodes = splitting(h, w, 1)
    # print(nnodes)
    y = Simpson(nnodes, h)
    g = Gauss3(nnodes)
    y_axis.append(y)
    z_axis.append(g)

# print(y_axis)
# print(z_axis)

for i in range(len(y_axis)):
    y_axis[i] = abs(NewtLeib - y_axis[i])
    z_axis[i] = abs(NewtLeib - z_axis[i])

# print(y_axis)
# print(z_axis)

plot.title('Абсолютная погрешность формул Симпсона и Гаусса')
plot.yscale(value='log')
plot.xscale(value='log')
plot.plot(x_axis, y_axis, color='red', linestyle='-', label='Симпсон')  # строит график
plot.plot(x_axis, z_axis, color='blue', linestyle='-', label='Гаусс')
plot.legend(loc='best')
plot.show()
