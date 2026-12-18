# Lab 4: interpolacja RBF

Wyprowadzenia wzorów użytych w kodzie. Numery slajdów dotyczą wykładu 9 (Radial basis functions).

- [rbf.py](rbf.py): zadanie 1, czyli siatka, macierz, dopasowanie (`fit`), wartości interpolantu (`evaluate`) i błędy (`errors`). Uruchomiony sam sprawdza błąd w środkach dla $`N = 5`$.
- [lab4.py](lab4.py): zadania 2 i 3, czyli dobór $`\beta`$, błędy na zbiorze testowym, wykresy i pomiar czasu.

Funkcja z zestawu 1 na obszarze $`D = [0, 2] \times [0, 3]`$:

```math
f(x, y) = \sin(\pi x) \, \sin\!\left(\frac{2\pi}{3} y\right) e^{-0{,}35 x}
```

## 1. Układ równań (slajdy 24-26)

Funkcja `fit` w `rbf.py`. Znamy wartości $`F_i = f(\mathbf{x}_i)`$ w $`K`$ punktach. Szukamy funkcji w postaci sumy $`K`$ „górek” o środkach w tych punktach:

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

## 3. Rozwiązanie układu (slajd 13)

`np.linalg.solve`, tak jak w instrukcji. Jest to eliminacja Gaussa z wyborem elementu głównego, czyli rozkład $`\Phi = P L U`$ ($`P`$ to permutacja wierszy, $`L`$ dolno-, $`U`$ górnotrójkątna). Dla macierzy $`2 \times 2`$ z punktu 1, gdzie $`\varphi = \varphi(r)`$, odejmujemy od drugiego wiersza pierwszy pomnożony przez $`\varphi`$:

```math
\left[\begin{array}{cc|c} 1 & \varphi & F_1 \\ \varphi & 1 & F_2 \end{array}\right]
\;\longrightarrow\;
\left[\begin{array}{cc|c} 1 & \varphi & F_1 \\ 0 & 1 - \varphi^2 & F_2 - \varphi F_1 \end{array}\right]
```

Z drugiego wiersza, a potem z pierwszego:

```math
a_2 = \frac{F_2 - \varphi F_1}{1 - \varphi^2}, \qquad a_1 = F_1 - \varphi a_2
```

Gdy górki są szerokie ($`\beta`$ małe), $`\varphi \to 1`$ i mianownik $`1 - \varphi^2 \to 0`$. Dzielimy przez różnicę prawie równych liczb, więc wagi rosną, a zaokrąglenia przestają być małe. Macierzy odwrotnej nie liczymy (slajd 13).

## 4. Uwarunkowanie i błąd w środkach (slajdy 11-12)

Sprawdzamy, jak błąd $`\delta \mathbf{F}`$ danych zmienia rozwiązanie o $`\delta \mathbf{a}`$:

```math
\Phi (\mathbf{a} + \delta \mathbf{a}) = \mathbf{F} + \delta \mathbf{F}
\quad\Rightarrow\quad
\Phi \, \delta \mathbf{a} = \delta \mathbf{F}
\quad\Rightarrow\quad
\|\delta \mathbf{a}\| \le \|\Phi^{-1}\| \, \|\delta \mathbf{F}\|
```

Z $`\mathbf{F} = \Phi \mathbf{a}`$ mamy $`\|\mathbf{F}\| \le \|\Phi\| \, \|\mathbf{a}\|`$. Mnożymy nierówności stronami:

```math
\frac{\|\delta \mathbf{a}\|}{\|\mathbf{a}\|} \le \kappa(\Phi) \, \frac{\|\delta \mathbf{F}\|}{\|\mathbf{F}\|}, \qquad \kappa(\Phi) = \|\Phi\| \, \|\Phi^{-1}\|
```

Samo zapisanie danych w komputerze daje błąd względny $`\varepsilon = 2{,}2 \cdot 10^{-16}`$, więc przy $`\kappa \approx 1 / \varepsilon`$ wagi mogą nie mieć żadnej poprawnej cyfry.

$`\kappa`$ nie liczymy, bo wymaga to kosztownego SVD. Sprawdzamy za to błąd w środkach $`\max_i |s(\mathbf{x}_i) - F_i|`$, czyli resztę $`\Phi \mathbf{a} - \mathbf{F}`$. Eliminacja z wyborem elementu głównego daje resztę rzędu $`\varepsilon \|\Phi\| \|\mathbf{a}\|`$. Przy złym uwarunkowaniu wagi są ogromne, więc reszta rośnie. Dopasowanie z błędem w środkach powyżej $`10^{-8}`$ odrzucamy.

## 5. Błędy

Funkcja `errors`. Punkty $`\mathbf{q}_j`$ losujemy równomiernie na $`D`$: generator daje $`(u, v)`$ równomiernie na $`[0, 1]^2`$, a my bierzemy $`(2u, 3v)`$. Rozciągnięcie każdej osi o stały czynnik zachowuje równomierność. W każdym z $`Q = 200`$ punktów:

```math
e_j = s(\mathbf{q}_j) - f(\mathbf{q}_j)
```

Podnosimy do kwadratu, żeby znaki się nie znosiły, liczymy średnią i pierwiastkujemy, żeby wrócić do jednostek funkcji:

```math
E_{RMS} = \sqrt{\frac{1}{Q} \sum_{j=1}^{Q} e_j^2}, \qquad E_{max} = \max_j |e_j|
```

## 6. Dlaczego przeszukujemy $`\beta h`$

Siatka ma $`N`$ punktów na każdej osi, więc kroki są różne:

```math
h_x = \frac{2}{N - 1}, \qquad h_y = \frac{3}{N - 1}
```

Najbliżsi sąsiedzi leżą wzdłuż osi $`x`$. To oni decydują o uwarunkowaniu, bo ich wiersze w $`\Phi`$ są najbardziej podobne. Dlatego przyjmujemy $`h = h_x`$ (funkcja `spacing`).

Wartość górki w sąsiednim punkcie:

```math
\varphi(h) = e^{-(\beta h)^2}
```

Zależy ona tylko od iloczynu $`\beta h`$, więc ten sam zakres pasuje do każdego $`N`$. Z $`\beta h`$ wracamy do $`\beta`$, dzieląc przez $`h`$:

```math
\beta = \frac{\beta h}{h} = \beta h \cdot \frac{N - 1}{2}
```

| $`\beta h`$ | $`\varphi(h)`$ | Znaczenie |
| --- | --- | --- |
| 0,25 | 0,94 | szerokie górki, dobra dokładność, złe uwarunkowanie |
| 1 | 0,37 | pośrednio |
| 4 | 0,0000001 | wąskie górki, sąsiedzi się nie „widzą” |

## 7. Pamięć i czas

Liczba punktów to $`K = N^2`$. Macierz ma $`K^2`$ liczb po 8 bajtów (slajd 32):

```math
8 K^2 = 8 (N^2)^2 = 8 N^4
```

`np.linalg.solve` rozkłada kopię macierzy, więc w pamięci są dwie macierze $`K \times K`$. Przed alokacją kod sprawdza, czy wolne jest $`16 K^2`$ bajtów.

Rozkład LU wymaga około $`2 K^3 / 3`$ działań:

```math
\frac{2 K^3}{3} = \frac{2 (N^2)^3}{3} = \frac{2 N^6}{3}
```

Ocena w $`Q`$ punktach to $`Q K = Q N^2`$ obliczeń funkcji bazowej. Po podwojeniu $`N`$:

```math
\frac{(2N)^4}{N^4} = 16, \qquad \frac{(2N)^6}{N^6} = 64, \qquad \frac{(2N)^2}{N^2} = 4
```
