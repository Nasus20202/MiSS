#set page(paper: "a4", margin: 1.5cm)
#set text(lang: "pl", size: 11pt)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 14pt, weight: "bold")[MiSS - Laboratorium 5] \
  Krzysztof Nasuta, s193328 \
  Filip Dawidowski, s193433
]

= Dane z zadania

// TODO: wstawić całkę i obszar podane przez prowadzącego na zajęciach.
Całka (przykład z wykładu):

$ V = integral_0^1 e^x dif x = e - 1 approx "1,7182818285". $

Wartość dokładną liczymy z funkcji pierwotnej: $integral_0^1 e^x dif x = [e^x]_0^1 = e^1 - e^0 = e - 1$.

Obszar $Omega = [0, 1]$, $abs(Omega) = 1$. Ograniczenie z góry funkcji podcałkowej: $h = max_Omega f = e$.

= Opis metod

*Hit and miss.* Losujemy $N$ punktów $(bold(x)_i, y_i)$ z rozkładem jednostajnym w prostopadłościanie $Omega times [0, h]$. Liczymy punkty pod wykresem, czyli $N_b = \#{i : y_i < f(bold(x)_i)}$. Całkę szacujemy jako ułamek objętości prostopadłościanu:

$ hat(V)_"HM" = abs(Omega) dot.op h dot.op N_b / N. $

*Wartość średnia.* Losujemy $N$ punktów $bold(x)_i$ z rozkładem jednostajnym w $Omega$ i szacujemy średnią wartość funkcji:

$ hat(V)_"MV" = abs(Omega) dot.op 1 / N sum_(i=1)^N f(bold(x)_i). $

Zgodnie z wykładem błąd tej metody szacujemy odchyleniem standardowym średniej:

$ sigma_c = abs(Omega) hat(sigma)_f / sqrt(N), quad hat(sigma)_f^2 = 1 / (N - 1) sum_(i=1)^N (f(bold(x)_i) - macron(f))^2. $

Obie metody mają zbieżność $tilde N^(-1\/2)$: dziesięć razy mniejszy błąd wymaga stu razy większego $N$.

*Implementacja i wydajność.* Losowanie i obliczanie $f$ są wektorowe (NumPy), bez pętli po próbach. Liczby losowe pochodzą z generatora PCG64 (`numpy.random.default_rng`). Dla dużych $N$ próby są przetwarzane w paczkach po $10^7$, więc zużycie pamięci jest stałe i program działa dla dowolnego całkowitego $N$. Sumy, liczba trafień i suma kwadratów są akumulowane między paczkami. Kod jest napisany dla $bold(x) in RR^n$: wystarczy zmienić `F`, `LOW`, `HIGH` i `H`.

= Wykresy

#figure(image("convergence.png", width: 85%), caption: [Błąd bezwzględny $abs(hat(V) - V)$ obu metod w funkcji liczby prób $N$ (skala log-log). Linia kropkowana: oszacowanie $sigma_c$ dla metody wartości średniej; linia przerywana: nachylenie $N^(-1\/2)$.])

= Wyniki

#figure(
  table(
    columns: 5,
    align: center,
    table.header[$N$][$hat(V)_"HM"$][$abs(hat(V)_"HM" - V)$][$hat(V)_"MV"$][$abs(hat(V)_"MV" - V)$],
    [$10^4$], ["1,737254"], [$"1,9" dot.op 10^(-2)$], ["1,719828"], [$"1,6" dot.op 10^(-3)$],
    [$10^5$], ["1,721624"], [$"3,3" dot.op 10^(-3)$], ["1,716676"], [$"1,6" dot.op 10^(-3)$],
    [$10^6$], ["1,718873"], [$"5,9" dot.op 10^(-4)$], ["1,717831"], [$"4,5" dot.op 10^(-4)$],
    [$10^7$], ["1,718157"], [$"1,2" dot.op 10^(-4)$], ["1,718165"], [$"1,2" dot.op 10^(-4)$],
    [$10^8$], ["1,718251"], [$"3,0" dot.op 10^(-5)$], ["1,718229"], [$"5,2" dot.op 10^(-5)$],
  ),
  caption: [Wyniki całkowania (ziarno generatora 193328).],
)

*Zbieżność.* Błąd obu metod maleje zgodnie z nachyleniem $N^(-1\/2)$, tak jak przewiduje wykład. Pojedyncze punkty odchylają się od prostej, bo błąd jest zmienną losową. Oszacowanie $sigma_c$ dobrze opisuje rzeczywisty błąd metody wartości średniej.

*Porównanie metod.* Metoda wartości średniej ma mniejszą wariancję niż hit and miss. Przy małym $N$ daje zwykle mniejszy błąd (dla $N = 10^4$ około 10 razy mniejszy). Przy dużym $N$ różnice między metodami są porównywalne z losowym rozrzutem wyników.

*Czas.* Dla $N = 10^8$ obliczenia trwają około "1,7" s (hit and miss) i "1,4" s (wartość średnia). Hit and miss jest wolniejsza, bo dla każdej próby losuje dodatkową współrzędną $y$.
