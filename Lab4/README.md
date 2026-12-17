# Lab 4: interpolacja RBF

Wyprowadzenia wzorów użytych w [lab4.py](lab4.py). Numery slajdów dotyczą wykładu 9 (Radial basis functions).

## 1. Układ równań (slajdy 24-26)

Funkcja `fit`. Znamy wartości $`F_i = f(\mathbf{x}_i)`$ w $`K`$ punktach. Szukamy funkcji w postaci sumy $`K`$ „górek” o środkach w tych punktach:

```math
s(\mathbf{x}) = \sum_{j=1}^{K} a_j \, \varphi(\|\mathbf{x} - \mathbf{x}_j\|)
```

Żądamy, żeby w każdym znanym punkcie wynik był dokładny:

```math
s(\mathbf{x}_i) = F_i, \quad i = 1, \dots, K
```

Podstawiamy $`\mathbf{x} = \mathbf{x}_i`$ do sumy:

```math
\sum_{j=1}^{K} a_j \, \varphi(\|\mathbf{x}_i - \mathbf{x}_j\|) = F_i
```

Oznaczamy znane liczby przez $`\Phi_{ij}`$:

```math
\Phi_{ij} = \varphi(\|\mathbf{x}_i - \mathbf{x}_j\|)
```

Zostaje $`K`$ równań z $`K`$ niewiadomymi $`a_j`$:

```math
\sum_{j=1}^{K} \Phi_{ij} \, a_j = F_i \quad\Longleftrightarrow\quad \Phi \mathbf{a} = \mathbf{F}
```

Przykład dla dwóch punktów odległych o $`r`$, gdzie $`\varphi(0) = 1`$:

```math
\begin{bmatrix} 1 & \varphi(r) \\ \varphi(r) & 1 \end{bmatrix}
\begin{bmatrix} a_1 \\ a_2 \end{bmatrix} =
\begin{bmatrix} F_1 \\ F_2 \end{bmatrix}
```

Funkcja `evaluate` liczy tę samą sumę w nowych punktach $`\mathbf{q}_j`$. To jeden iloczyn macierzy i wektora:

```math
s(\mathbf{q}_j) = \sum_{i=1}^{K} \varphi(\|\mathbf{q}_j - \mathbf{x}_i\|) \, a_i
```

## 2. Elementy macierzy (slajd 22)

Funkcja `rbf_matrix`. Funkcja Gaussa:

```math
\varphi(r) = e^{-(\beta r)^2}
```

Podnosimy iloczyn do kwadratu:

```math
\varphi(r) = e^{-\beta^2 r^2}
```

Kwadrat odległości dwóch punktów na płaszczyźnie:

```math
r^2 = (x_i - x_j)^2 + (y_i - y_j)^2
```

Potrzebne jest tylko $`r^2`$, więc kod nie liczy pierwiastka (`cdist` z opcją `sqeuclidean`).

**Zerowanie małych elementów.** Pytamy, kiedy element jest mniejszy niż $`10^{-30}`$:

```math
e^{-(\beta r)^2} < 10^{-30}
```

Logarytmujemy obie strony:

```math
-(\beta r)^2 < -30 \ln 10
```

Mnożymy przez $`-1`$, co odwraca znak nierówności:

```math
(\beta r)^2 > 30 \ln 10 \approx 69{,}08
```

Pierwiastkujemy:

```math
\beta r > 8{,}31
```

Zerujemy więc tylko pary punktów bardzo odległych względem szerokości górki. Wartość $`10^{-30}`$ jest dużo mniejsza od precyzji maszynowej $`2{,}2 \cdot 10^{-16}`$.

## 3. Dlaczego można użyć Cholesky'ego (slajd 27)

**Symetria.** Odległość nie zależy od kolejności punktów:

```math
\|\mathbf{x}_i - \mathbf{x}_j\| = \|\mathbf{x}_j - \mathbf{x}_i\| \quad\Rightarrow\quad \Phi_{ij} = \Phi_{ji}
```

**Dodatnia określoność.** Trzeba pokazać, że $`\mathbf{a}^T \Phi \mathbf{a} > 0`$ dla każdego $`\mathbf{a} \neq \mathbf{0}`$. Funkcję Gaussa w 2D zapisujemy jako całkę Fouriera:

```math
e^{-\beta^2 \|\mathbf{r}\|^2} = \frac{1}{4 \pi \beta^2} \int_{\mathbb{R}^2} e^{-\|\boldsymbol{\omega}\|^2 / (4 \beta^2)} \, e^{i \boldsymbol{\omega} \cdot \mathbf{r}} \, d\boldsymbol{\omega}
```

Rozpisujemy iloczyn:

```math
\mathbf{a}^T \Phi \mathbf{a} = \sum_{j=1}^{K} \sum_{k=1}^{K} a_j a_k \, e^{-\beta^2 \|\mathbf{x}_j - \mathbf{x}_k\|^2}
```

Podstawiamy całkę dla $`\mathbf{r} = \mathbf{x}_j - \mathbf{x}_k`$ i wciągamy sumy pod całkę:

```math
\mathbf{a}^T \Phi \mathbf{a} = \frac{1}{4 \pi \beta^2} \int_{\mathbb{R}^2} e^{-\|\boldsymbol{\omega}\|^2 / (4 \beta^2)} \sum_{j=1}^{K} \sum_{k=1}^{K} a_j a_k \, e^{i \boldsymbol{\omega} \cdot \mathbf{x}_j} e^{-i \boldsymbol{\omega} \cdot \mathbf{x}_k} \, d\boldsymbol{\omega}
```

Podwójna suma to liczba zespolona razy jej sprzężenie, czyli kwadrat modułu:

```math
\mathbf{a}^T \Phi \mathbf{a} = \frac{1}{4 \pi \beta^2} \int_{\mathbb{R}^2} e^{-\|\boldsymbol{\omega}\|^2 / (4 \beta^2)} \left| \sum_{j=1}^{K} a_j \, e^{i \boldsymbol{\omega} \cdot \mathbf{x}_j} \right|^2 d\boldsymbol{\omega}
```

Oba czynniki pod całką są nieujemne. Dla różnych punktów $`\mathbf{x}_j`$ suma w module nie jest wszędzie zerem, więc całka jest dodatnia.

W komputerze zaokrąglenia mogą zepsuć tę własność, gdy $`\beta`$ jest małe. Wtedy rozkład się nie udaje i kod zapisuje „Cholesky failed”.

## 4. Rozwiązanie układu

`cho_factor` i `cho_solve`. Szukamy macierzy dolnotrójkątnej $`L`$, dla której:

```math
\Phi = L L^T
```

Dla macierzy $`2 \times 2`$ z punktu 1 oznaczamy $`\varphi = \varphi(r)`$:

```math
\begin{bmatrix} 1 & \varphi \\ \varphi & 1 \end{bmatrix} =
\begin{bmatrix} l_{11} & 0 \\ l_{21} & l_{22} \end{bmatrix}
\begin{bmatrix} l_{11} & l_{21} \\ 0 & l_{22} \end{bmatrix} =
\begin{bmatrix} l_{11}^2 & l_{11} l_{21} \\ l_{11} l_{21} & l_{21}^2 + l_{22}^2 \end{bmatrix}
```

Porównujemy elementy po kolei:

```math
l_{11}^2 = 1 \quad\Rightarrow\quad l_{11} = 1
```

```math
l_{11} l_{21} = \varphi \quad\Rightarrow\quad l_{21} = \varphi
```

```math
l_{21}^2 + l_{22}^2 = 1 \quad\Rightarrow\quad l_{22} = \sqrt{1 - \varphi^2}
```

Gdy górki są bardzo szerokie, $`\varphi \to 1`$ i $`l_{22} \to 0`$. Pod pierwiastkiem zostaje różnica prawie równych liczb. Po zaokrągleniu może wyjść zero lub liczba ujemna i wtedy rozkład zawodzi.

Mając $`L`$, podstawiamy rozkład do układu:

```math
L L^T \mathbf{a} = \mathbf{F}
```

Oznaczamy $`\mathbf{z} = L^T \mathbf{a}`$ i rozwiązujemy dwa układy trójkątne:

```math
L \mathbf{z} = \mathbf{F}, \qquad L^T \mathbf{a} = \mathbf{z}
```

W pierwszym niewiadome wyliczamy od góry, w drugim od dołu. Nie liczymy macierzy odwrotnej (slajd 13).

## 5. Ostrzeżenie o uwarunkowaniu (slajdy 11-12)

Sprawdzamy, jak błąd $`\delta \mathbf{F}`$ danych zmienia rozwiązanie o $`\delta \mathbf{a}`$:

```math
\Phi (\mathbf{a} + \delta \mathbf{a}) = \mathbf{F} + \delta \mathbf{F}
```

Odejmujemy $`\Phi \mathbf{a} = \mathbf{F}`$:

```math
\Phi \, \delta \mathbf{a} = \delta \mathbf{F}
```

Rozwiązujemy względem $`\delta \mathbf{a}`$ i bierzemy normy:

```math
\|\delta \mathbf{a}\| \le \|\Phi^{-1}\| \, \|\delta \mathbf{F}\|
```

Z $`\mathbf{F} = \Phi \mathbf{a}`$ mamy też:

```math
\|\mathbf{F}\| \le \|\Phi\| \, \|\mathbf{a}\|
```

Mnożymy nierówności stronami i dzielimy przez $`\|\mathbf{a}\| \, \|\mathbf{F}\|`$:

```math
\frac{\|\delta \mathbf{a}\|}{\|\mathbf{a}\|} \le \|\Phi\| \, \|\Phi^{-1}\| \, \frac{\|\delta \mathbf{F}\|}{\|\mathbf{F}\|}
```

Czynnik wzmacniający błąd to wskaźnik uwarunkowania:

```math
\kappa(\Phi) = \|\Phi\| \, \|\Phi^{-1}\|
```

`dpocon` szacuje jego odwrotność `rcond`. Same zaokrąglenia dają błąd względny rzędu $`\varepsilon = 2{,}2 \cdot 10^{-16}`$, więc ostrzegamy, gdy:

```math
\frac{1}{\kappa(\Phi)} < \varepsilon \quad\Longleftrightarrow\quad \kappa(\Phi) \, \varepsilon > 1
```

Używamy normy 1, czyli największej sumy modułów w kolumnie. Elementy $`\Phi`$ są nieujemne, więc moduł można pominąć (`phi.sum(axis=0).max()`):

```math
\|\Phi\|_1 = \max_j \sum_{i=1}^{K} \Phi_{ij}
```

Wykład definiuje $`\kappa`$ przez wartości osobliwe. To ten sam wskaźnik w normie 2, ale jego dokładne obliczenie wymaga kosztownego SVD.

## 6. Błędy

Funkcja `errors`. W każdym z $`Q = 200`$ punktów:

```math
e_j = s(\mathbf{q}_j) - f(\mathbf{q}_j)
```

Podnosimy do kwadratu, żeby znaki się nie znosiły, liczymy średnią i pierwiastkujemy, żeby wrócić do jednostek funkcji:

```math
E_{RMS} = \sqrt{\frac{1}{Q} \sum_{j=1}^{Q} e_j^2}, \qquad E_{max} = \max_j |e_j|
```

## 7. Dlaczego przeszukujemy $`\beta h`$

Sąsiednie punkty siatki są odległe o:

```math
h = \frac{1}{N - 1}
```

Wartość górki w sąsiednim punkcie:

```math
\varphi(h) = e^{-(\beta h)^2}
```

Zależy ona tylko od iloczynu $`\beta h`$, więc ten sam zakres pasuje do każdego $`N`$. Z $`\beta h`$ wracamy do $`\beta`$, dzieląc przez $`h`$:

```math
\beta = \frac{\beta h}{h} = \beta h \cdot (N - 1)
```

| $`\beta h`$ | $`\varphi(h)`$ | Znaczenie |
| --- | --- | --- |
| 0,25 | 0,94 | szerokie górki, dobra dokładność, złe uwarunkowanie |
| 1 | 0,37 | pośrednio |
| 4 | 0,0000001 | wąskie górki, sąsiedzi się nie „widzą” |

## 8. Pamięć i czas

Liczba punktów to $`K = N^2`$. Macierz ma $`K^2`$ liczb po 8 bajtów (slajd 32):

```math
8 K^2 = 8 (N^2)^2 = 8 N^4
```

Maska w `rbf_matrix` zajmuje dodatkowo 1 bajt na element, stąd mnożnik w kodzie:

```math
\frac{8 + 1}{8} = 1{,}125
```

Rozkład Cholesky'ego wymaga około $`K^3 / 3`$ działań (LU około $`2 K^3 / 3`$):

```math
\frac{K^3}{3} = \frac{(N^2)^3}{3} = \frac{N^6}{3}
```

Ocena w $`Q`$ punktach to $`Q K = Q N^2`$ obliczeń funkcji bazowej. Po podwojeniu $`N`$:

```math
\frac{(2N)^4}{N^4} = 16, \qquad \frac{(2N)^6}{N^6} = 64, \qquad \frac{(2N)^2}{N^2} = 4
```
