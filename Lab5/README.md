# Lab 5: całkowanie Monte Carlo

Wyprowadzenia wzorów użytych w [lab5.py](lab5.py). Numery slajdów dotyczą wykładu 10-11 (Stochastic methods).

Szukamy całki po obszarze $`\Omega`$ o objętości $`|\Omega|`$:

```math
V = \int_{\Omega} f(\mathbf{x}) \, d\Omega
```

## 1. Wartość dokładna

`EXACT`. Dla przykładu z wykładu (slajd 8) funkcją pierwotną $`e^x`$ jest $`e^x`$:

```math
V = \int_0^1 e^x \, dx = \left[ e^x \right]_0^1 = e^1 - e^0 = e - 1 \approx 1{,}71828
```

## 2. Losowanie punktów w obszarze

Funkcja `sample`. Generator daje $`u`$ z przedziału $`[0, 1)`$. Mnożymy przez długość przedziału:

```math
0 \le (b - a) \, u < b - a
```

Dodajemy początek przedziału:

```math
a \le a + (b - a) \, u < b
```

Robimy to osobno dla każdej współrzędnej. Objętość obszaru to iloczyn długości boków (`VOLUME`):

```math
|\Omega| = \prod_{k} (b_k - a_k)
```

## 3. Metoda wartości średniej (slajdy 4-5)

Funkcja `mean_value`. Punkt $`X`$ losowany równomiernie ma gęstość $`1 / |\Omega|`$. Wartość oczekiwana $`f(X)`$:

```math
E[f(X)] = \int_{\Omega} f(\mathbf{x}) \, \frac{1}{|\Omega|} \, d\Omega
```

Stałą wyciągamy przed całkę:

```math
E[f(X)] = \frac{1}{|\Omega|} \int_{\Omega} f(\mathbf{x}) \, d\Omega = \frac{V}{|\Omega|}
```

Mnożymy przez $`|\Omega|`$:

```math
V = |\Omega| \, E[f(X)]
```

Wartość oczekiwaną zastępujemy średnią z $`N`$ losowań:

```math
\hat{V}_{MV} = |\Omega| \cdot \frac{1}{N} \sum_{i=1}^{N} f(\mathbf{x}_i)
```

## 4. Hit and miss (slajd 3, instrukcja wzór 2)

Funkcja `hit_and_miss`. Losujemy punkt $`(\mathbf{x}, y)`$ w pudełku $`\Omega \times [0, h]`$. Objętość pudełka to $`|\Omega| \, h`$, a część pod wykresem ma objętość $`V`$. Prawdopodobieństwo trafienia:

```math
p = \frac{V}{|\Omega| \, h}
```

Mnożymy przez $`|\Omega| \, h`$:

```math
V = |\Omega| \, h \, p
```

Prawdopodobieństwo zastępujemy częstością trafień, $`N_b`$ z $`N`$ prób:

```math
\hat{V}_{HM} = |\Omega| \, h \, \frac{N_b}{N}
```

Wzór wymaga $`0 \le f \le h`$. Gdy $`f > h`$, część objętości wystaje poza pudełko i wynik jest za mały, dlatego kod przerywa wtedy obliczenia.

## 5. Błąd metody wartości średniej (slajdy 7-8)

Niech $`\sigma_f^2`$ oznacza wariancję $`f(X)`$. Losowania są niezależne, więc wariancje się dodają:

```math
\mathrm{Var}\left( \sum_{i=1}^{N} f(\mathbf{x}_i) \right) = N \sigma_f^2
```

Stała wychodzi z wariancji w kwadracie:

```math
\mathrm{Var}(\hat{V}_{MV}) = \frac{|\Omega|^2}{N^2} \cdot N \sigma_f^2
```

Skracamy $`N`$:

```math
\mathrm{Var}(\hat{V}_{MV}) = \frac{|\Omega|^2 \sigma_f^2}{N}
```

Pierwiastkujemy:

```math
\sigma_{MV} = \frac{|\Omega| \, \sigma_f}{\sqrt{N}}
```

Dla przykładu $`|\Omega| = 1`$. Wariancja to średnia kwadratu minus kwadrat średniej:

```math
\sigma_f^2 = \int_0^1 e^{2x} \, dx - (e - 1)^2
```

```math
\sigma_f^2 = \frac{e^2 - 1}{2} - (e - 1)^2 \approx 3{,}1945 - 2{,}9525 = 0{,}2420
```

```math
\sigma_f \approx 0{,}492
```

Kod nie zna tego wzoru dla dowolnej funkcji, więc szacuje $`\sigma_f`$ z osobnej próby miliona punktów (`std(ddof=1)`, czyli dzielenie przez $`N - 1`$, slajd 7).

## 6. Błąd hit and miss

Pojedyncza próba daje 1 z prawdopodobieństwem $`p`$ albo 0. Oznaczmy ją $`B`$. Ponieważ $`1^2 = 1`$ i $`0^2 = 0`$:

```math
E[B^2] = E[B] = p
```

```math
\mathrm{Var}(B) = E[B^2] - (E[B])^2 = p - p^2 = p (1 - p)
```

Suma $`N`$ niezależnych prób:

```math
\mathrm{Var}(N_b) = N p (1 - p)
```

Mnożnik $`|\Omega| h / N`$ wychodzi w kwadracie:

```math
\mathrm{Var}(\hat{V}_{HM}) = \frac{|\Omega|^2 h^2}{N^2} \cdot N p (1 - p) = \frac{|\Omega|^2 h^2 \, p (1 - p)}{N}
```

Podstawiamy $`|\Omega| h p = V`$:

```math
\mathrm{Var}(\hat{V}_{HM}) = \frac{V \, |\Omega| h \, (1 - p)}{N}
```

Mnożymy $`|\Omega| h`$ przez nawias i jeszcze raz podstawiamy $`|\Omega| h p = V`$:

```math
\mathrm{Var}(\hat{V}_{HM}) = \frac{V (|\Omega| h - V)}{N}
```

Pierwiastkujemy (`sigma_hm` to licznik):

```math
\sigma_{HM} = \frac{\sqrt{V (|\Omega| h - V)}}{\sqrt{N}}
```

Dla przykładu $`|\Omega| h = e`$ i $`V = e - 1`$:

```math
\sqrt{(e - 1)(e - (e - 1))} = \sqrt{e - 1} \approx 1{,}311
```

## 7. Porównanie metod

Stosunek błędów nie zależy od $`N`$, bo $`\sqrt{N}`$ się skraca:

```math
\frac{\sigma_{HM}}{\sigma_{MV}} = \frac{1{,}311}{0{,}492} \approx 2{,}66
```

Błąd maleje jak $`1 / \sqrt{N}`$, więc dla tego samego błędu hit and miss potrzebuje $`2{,}66^2 \approx 7{,}1`$ razy więcej prób.

**Hit and miss nigdy nie ma mniejszego błędu.** Z $`0 \le f \le h`$ wynika:

```math
f^2 \le h f
```

Całkujemy po $`\Omega`$:

```math
\int_{\Omega} f^2 \, d\Omega \le h V
```

Mnożymy przez $`|\Omega|`$ i odejmujemy $`V^2`$:

```math
|\Omega| \int_{\Omega} f^2 \, d\Omega - V^2 \le |\Omega| h V - V^2
```

Po lewej stoi $`|\Omega|^2 \sigma_f^2`$, po prawej $`V (|\Omega| h - V)`$, czyli:

```math
\sigma_{MV} \le \sigma_{HM}
```

## 8. Nachylenie na wykresie (slajdy 8-9)

Obie metody mają błąd $`E = C / \sqrt{N}`$. Logarytmujemy:

```math
\log E = \log C - \frac{1}{2} \log N
```

Na wykresie log-log to prosta o nachyleniu $`-1/2`$. Dziesięć razy mniejszy błąd wymaga $`10^2 = 100`$ razy więcej prób.

## 9. Błąd z 20 przebiegów

Jeden przebieg może przypadkiem trafić blisko wyniku, więc uśredniamy kwadraty błędów z $`R = 20`$ przebiegów:

```math
E_{RMS} = \sqrt{\frac{1}{R} \sum_{r=1}^{R} (\hat{V}_r - V)^2}
```

Obie metody średnio dają $`V`$, więc $`E[(\hat{V} - V)^2]`$ to wariancja. Dlatego $`E_{RMS}`$ przybliża $`\sigma_{MV}`$ lub $`\sigma_{HM}`$.

## 10. Paczki i wątki

Sumę można liczyć częściami, a wynik się nie zmienia:

```math
\sum_{i=1}^{N} f(\mathbf{x}_i) = \sum_{\text{paczki}} \; \sum_{i \in \text{paczka}} f(\mathbf{x}_i)
```

Tak samo dodaje się liczby trafień. W pamięci jest więc tylko jedna paczka na wątek, niezależnie od $`N`$.
