import math
import matplotlib.pyplot as plot
import sympy
import numpy


def function(z):
    if z > 15:
        y = 50 + 1/3*math.cos(z/2)
    else:
        y = 51
    return y


def run_method(a, b, c, d, N):
    alpha = [0] * (N+1)
    alpha[0] = 0
    alpha[1] = -c[0]/b[0]
    beta = [0] * (N+1)
    beta[0] = 0
    beta[1] = d[0]/b[0]
    x = [0] * (N+1)
    for i in range(1, N):
        new_alpha = -c[i]/(a[i] * alpha[i] + b[i])
        alpha[i+1] = new_alpha
        new_beta = (d[i] - a[i] * beta[i])/(a[i] * alpha[i] + b[i])
        beta[i+1] = new_beta
    x_n = (d[N-1] - a[N-1] * beta[N-1])/(b[N-1] + a[N-1] * alpha[N-1])   # = beta[N]
    x[N-1] = x_n
    for j in range(N-1, 0, -1):
        new_x = alpha[j] * x[j] + beta[j]
        x[j-1] = new_x

    return x


# print("Введите начало отрезка: ")
# a = int(input())
a = 10
# print("Введите конец отрезка: ")
# b = int(input())
b = 20
# print("Введите кол-во промежутков: ")
# N = int(input())
N = 4
# n = N + 1   # число узлов
h = [0]*N
for i in range(0, N):
    hh = (b-a) / N    # шаг сетки узлов сплайна
# count = 0
snodes = [0] * (N+1)
snodes[0] = a
snodes[N] = b
for i in range(1, N):
    snodes[i] = a + hh*i
snodes[2] = (snodes[2] + snodes[1])/2
snodes[3] = (snodes[3] + snodes[4])/2
for i in range(0, N):
    q = snodes[i+1] - snodes[i]
    h[i] = q
values = [0] * (N + 1)
values[0] = function(a)
values[N] = function(b)
for i in range(1, N):
    values[i] = function(snodes[i])


# print("Введите значение первой производной в начале отрезка: ")
# A1 = float(input())
A1 = 1
# print("Введите значение второй производной в конце отрезка: ")
# B1 = float(input())
B1 = 0

# Построение сплайна
x = sympy.symbols('x')
alpha = [0] * N   # поддиагональ
beta = [0] * N    # главная диагональ
gamma = [0] * N   # наддиагональ
delta = [0] * N   # правые части
Spline = [0] * N

alpha[0] = 0
for i in range(1, N):
    alpha[i] = 1/6 * h[i-1]
beta[0] = h[0]/3
for i in range(1, N):
    beta[i] = 1/3 * (h[i-1]+h[i])
for i in range(0, N-1):
    gamma[i] = 1/6 * h[i]
gamma[N-1] = 0
# print(len(alpha), len(beta), len(gamma))
# print(alpha, beta, gamma)

first_delta = (values[1] - values[0])/h[0] - A1
delta[0] = first_delta
for i in range(1, N-1):
    new_delta = ((values[i+1] - values[i])/h[i]) - ((values[i] - values[i-1])/h[i-1])
    delta[i] = new_delta
last_delta = ((values[N] - values[N-1])/h[N-1]) - ((values[N-1] - values[N-2])/h[N-2]) - (h[N-1]*B1/6)
delta[N-1] = last_delta
# print(delta, len(delta))

RESULT = run_method(alpha, beta, gamma, delta, N)
# RESULT.insert(0, A1)
RESULT[N] = B1
print("Решение системы методом прогонки:", RESULT)

# for i in range(1, N+1):
#     Spline_piece = values[i-1] * (snodes[i] - x)/h + values[i] * (x - snodes[i-1])/h + RESULT[i-1] * ((snodes[i] - x)**3 - h*h*(snodes[i] - x))/(6*h) + RESULT[i] * ((x - snodes[i-1])**3 - h*h*(x - snodes[i-1]))/(6*h)
#     Spline[i-1] = Spline_piece
# print("Итоговый сплайн:", Spline)
# # print(len(Spline))


def Spline_value(y):
    for i in range(0, N):
        if y >= snodes[i] and y <= snodes[i+1]:
            value = (values[i] * (snodes[i+1] - y)/h[i] + values[i+1] * (y - snodes[i])/h[i] + RESULT[i] * ((snodes[i+1] - y)**3 - h[i]*h[i]*(snodes[i+1] - y))/(6*h[i]) + RESULT[i+1] * ((y - snodes[i])**3 - h[i]*h[i]*(y - snodes[i]))/(6*h[i]))
            return value


# print("Значение сплайна:", Spline_value(5))
# print("Значение функции:", function(5))

# Производные
# eps = 10**(-4)
eps = 1
for i in range(1, 8):
    eps = eps/10
    left_second = 1/(eps*eps) * (Spline_value(a) - 2*Spline_value(a+eps) + Spline_value(a+2*eps))
    right_second = 1/(eps*eps) * (Spline_value(b) - 2*Spline_value(b-eps) + Spline_value(b-2*eps))
    left_first = 1/eps * (Spline_value(a+eps) - Spline_value(a))
    right_first = 1/eps * (Spline_value(b-eps) - Spline_value(b))
    print("eps =", '%8.2e' % eps, "   f'(a) =", '%15.12f' % left_first, "   f''(b) =", right_second)
# print("Первая производная слева:", left_first)
# print("Первая производная справа:", right_first)
# print("Вторая производная слева:", left_second)
# print("Вторая производная справа:", right_second)


# График
plot.title('График функции и сплайна')
plot.xlabel('x_axis')
plot.ylabel('y_axis')
k = 0
x_axis = [0] * 1000*N
y_axis = [0] * 1000*N
z_axis = [0] * 1000*N
new_axis = numpy.linspace(a, b, 1000*N)
for i in range(0, 1000*N):
    z_axis[i] = Spline_value(new_axis[i])
    x_axis[i] = new_axis[i]
# for i in range(0, 1000*N):
    y_axis[i] = function(x_axis[i])
# print(x_axis[1000*N-1], y_axis[1000*N-1], z_axis[1000*N-1])
plot.plot(x_axis, y_axis, color='red', linestyle='-', label='График функции')
plot.plot(x_axis, z_axis, color='blue', linestyle='-', label='Сплайн')
plot.scatter(snodes, values, color='black')
plot.legend(loc='best')
plot.show()
