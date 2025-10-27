import math
import sympy
import matplotlib.pyplot as plot
import numpy
from sympy.calculus.util import minimum, maximum, Interval
from functools import lru_cache

x, y = sympy.symbols('x,y')


def f(x):
    y = 1 / (1 + x**3)
    return y


sympy.plot(f(x), (x, 1, 5), title='График функции')   # график функции


@lru_cache(None)
def divided_difference(nodes, ans):
    if len(nodes) == 1:
        return ans[0]
    elif len(nodes) == 2:
        return (ans[1] - ans[0]) / (nodes[1] - nodes[0])
    else:
        return (divided_difference(nodes[1:], ans[1:]) - divided_difference(nodes[:-1], ans[:-1])) / (nodes[-1] - nodes[0])

# Таблица значений в узлах равномерной сетки
print("Write the number of nodes:")
m = int(input())
n = m+1
a = 1
b = 5
fa = f(a)
fb = f(b)
n1 = n - 2            # число узлов, в которых значения ф-ии нужно найти, т.к. в a и b значения известны
h = (b - a)/(n1 + 1)    # шаг сетки
divers = []
count = 0
nodes = []
nodes.append(a)
ans = []
ans.append(fa)
divers.append(divided_difference(tuple(nodes), tuple(ans)))
#print("first =", divers)
c = 1
while (count != n1):
    c += h
    d = f(c)
    count += 1
    nodes.append(c)
    ans.append(d)
    divers.append(divided_difference(tuple(nodes), tuple(ans)))
    #print("inc =", divers)
nodes.append(b)
ans.append(fb)
divers.append(divided_difference(tuple(nodes), tuple(ans)))
#print("last =", divers, "\n")

print("Таблица значений функции:")
for i in range(0, n):
    print("f(" + str(nodes[i]) + ") = " + str(ans[i]))
print("\n")



#Ньютон
sk = 1
mnozg = []
mnozg.append(345)
for i in range(0, n-1):
    sk *= (x - nodes[i])
    mnozg.append(sk)
    #print("coef =", coef)

newt = ans[0]
for i in range(1, n):
    slog = mnozg[i] * divers[i]
    newt += slog
    #print("newt =", newt)


print("Исходный вид полинома Ньютона:")
print(newt, "\n")
Nres = sympy.expand(newt)
print("Канонический вид полинома Ньютона:")
print(Nres, "\n")


# Лагранж
number = 0            # номер знаменателя в полиноме Лагранжа


def denominator(number):
    s = 0
    p = 1
    q = 0             # счетчик числа сомножителей
    while q != n - 1:
        if (s != number):
            t = nodes[number] - nodes[s]
            p = p * t
            q += 1
            s += 1
        else:
            s += 1
    return p

den = []  #массив знаменателей для полинома Лагранжа
for number in range(0, n):
    y = denominator(number)
    den.append(y)
#print("Знаменатели полинома Лагранжа:", den)

suml = 0
for j in range(0, n):
    eleml = 1
    for i in range(0, n):
        if i != j:
            eleml *= (x - nodes[i])
            #print("elenl = ", eleml)
        if i == n-1:
            eleml = eleml / den[j]
            #print("eleml / = ", eleml)
            eleml = eleml * ans[j]
            #print("eleml * = ", eleml)
    suml += eleml

print("Исходный вид полинома Лагранжа:")
print(suml, "\n")

Lres = suml
ELres = sympy.expand(suml)
print("Канонический вид полинома Лагранжа:")
g = suml.subs(x, 5)
print(ELres, "\n")
print("Значение полинома Лагранжа в точке 5:", g)

sympy.plot(Lres, (x, 1, 5), title = 'Полином Лагранжа')   #график полинома Лагранжа

sympy.plot(newt, (x, 1, 5), title = 'Полином Ньютона')   #граик полинома Ньютона


# Погрешность интерполяции
print("\n")
fx = 1 / (1 + x**3)
dfx = fx

for i in range(0, n):  # ищем n+1 производную
    dfx = dfx.diff(x)
    print("Производная порядка " + str(i+1) + ":", dfx)


plot.title('Производная порядка n+1')
plot.xlabel('x_axis')
plot.ylabel('y_axis')
maxy = -99999999999999999999
x_axis = numpy.linspace(1, 5, 100)
# print('======', x_axis)
y_axis = [dfx.subs(x, i) for i in x_axis]
for i in range(0, 100):
    if y_axis[i] > maxy:
        maxy = y_axis[i]
plot.plot(x_axis, y_axis)

print("Максимум производной порядка n+1:", maxy, "\n")
plot.show()



M = abs(maxy / sympy.factorial(n))
rewq = 1
for i in range(0, n):
    rewq *= (x - nodes[i])
#result = sympy.expand(rewq)
aresult = M * abs(rewq)
print("Оценка сверху для погрешности:", aresult, "\n")



#График абсолютной погрешности интерполяции
plot.title('Абсолютная погрешность интерполяции функции полиномом Лагранжа и приближенная погрешность')
plot.xlabel('x-axis')
plot.ylabel('y-axis')
maxz = -99999999999999
x_axis = numpy.linspace(1, 5, 10000)
#pol = newt(n)
pol = Lres
######print(pol)
y_axis = [(abs(f(x) - pol)).subs(x, i) for i in x_axis]   #абсолютная
z_axis = [aresult.subs(x, i) for i in x_axis]  #приближенная
#for i in range(0, 10000):
#    if z_axis[i] > maxz:
#        maxz = z_axis[i]
#print("maxz =", maxz)
#plot.ylim(0, maxz)  #ограничение на ось игриков
if n == 10:
    plot.ylim(0, 0.0015)
elif n == 15:
    plot.ylim(0, 4 * 10**(-5))
elif n == 20:
    plot.ylim(0, 2 * 10**(-6))
elif n == 25:
    plot.ylim(0, 3 * 10**(-7))
elif n == 30:
    plot.ylim(0, 10**(-8))
elif n == 35:
    plot.ylim(0, 2.5 * 10 ** (-9))
elif n == 40:
    plot.ylim(0, 3.5 * 10**(-8))
elif n == 50:
    plot.ylim(0, 2.5 * 10**(-5))
elif n == 60:
    plot.ylim(0, 0.025)

plot.plot(x_axis, y_axis, color = 'red', linestyle = '-', label = 'Абсолютная')  #строит график
plot.plot(x_axis, z_axis, color = 'blue', linestyle = '-', label = 'Приближенная')
plot.legend(loc = 'best')
plot.show()


#Чебышевские узлы
Chnodes = []
Chans = []
for k in range(0, n):
    node = 3 + 2 * math.cos(((2*k + 1)*math.pi) / (2*n))
    Chnodes.append(node)
    chanswer = f(node)
    Chans.append(chanswer)



#Вывод Чебышевской сетки и значений функции в ее узлах
print("Чебышевская сетка и значения функции в ней:")
for i in range(0, n):
    print("f(" + str(Chnodes[i]) + ") = " + str(Chans[i]))
print("\n")
#print(Chnodes)
#print(Chans)

cheb = 1
for i in range(0, n):
    cheb *= (x - Chnodes[i])
cheb = M * abs(cheb)
print("Оценка сверху для погрешности по узлам Чебышева:", cheb, "\n")

#Лагранж для Чебышевских узлов
numberch = 0            # номер знаменателя в полиноме Лагранжа для Чебышевских узлов
def denominatorch(numberch):
    s = 0
    p = 1
    q = 0             # счетчик числа сомножителей
    while q != n - 1:
        if (s != numberch):
            t = Chnodes[numberch] - Chnodes[s]
            p = p * t
            q += 1
            s += 1
        else:
            s += 1
    return p

dench = []  #массив знаменателей для полинома Лагранжа по Чебышевским узлам
for numberch in range(0, n):
    y = denominatorch(numberch)
    dench.append(y)
#print("Знаменатели полинома Лагранжа:", dench)

sumlch = 0
for j in range(0, n):
    eleml = 1
    for i in range(0, n):
        if i != j:
            eleml *= (x - Chnodes[i])
            #print("elenl = ", eleml)
        if i == n-1:
            eleml = eleml / dench[j]
            #print("eleml / = ", eleml)
            eleml = eleml * Chans[j]
            #print("eleml * = ", eleml)
    sumlch += eleml


print("Исходный вид полинома Лагранжа по Чебышевским узлам:")
print(sumlch, "\n")

Lresch = sumlch
ELresch = sympy.expand(sumlch)
print("Канонический вид полинома Лагранжа по Чебышевским узлам:")
print(ELresch, "\n")

sympy.plot(Lresch, (x, 1, 5), title = 'Полином Лагранжа по Чебышевским узлам')   #график полинома Лагранжа

#График абсолютной погрешности интерполяции по Чебышевским узлам
plot.title('Абсолютная погрешность интерполяции функции полиномом Лагранжа и прибилженная погрешность по Чеб. узлам')
plot.xlabel('x-axis')
plot.ylabel('y-axis')
#maxz = -99999999999999
x_axis = numpy.linspace(1, 5, 10000)
pol = Lresch
######print(pol)
y_axis = [(abs(f(x) - pol)).subs(x, i) for i in x_axis]   #абсолютная
z_axis = [cheb.subs(x, i) for i in x_axis]  #приближенная

if n == 10:
    plot.ylim(0, 0.00025)
elif n == 15:
    plot.ylim(0, 3 * 10**(-6))
elif n == 20:
    plot.ylim(0, 1.4 * 10**(-8))
elif n == 25:
    plot.ylim(0, 3.5 * 10**(-10))
elif n == 30:
    plot.ylim(0, 8 * 10**(-12))
elif n == 35:
    plot.ylim(0, 10**(-13))
elif n == 40:
    plot.ylim(0, 1.3 * 10**(-15))
elif n == 50:
    plot.ylim(0, 2.5 * 10**(-15))
elif n == 60:
    plot.ylim(0, 2 * 10**(-15))

plot.plot(x_axis, y_axis, color = 'red', linestyle = '-', label = 'Абсолютная')  #строит график
plot.plot(x_axis, z_axis, color = 'blue', linestyle = '-', label = 'Приближенная')
plot.legend(loc = 'best')
plot.show()
