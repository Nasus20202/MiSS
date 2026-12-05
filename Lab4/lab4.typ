#set page(paper: "a4", margin: 1.5cm)
#set text(lang: "pl", size: 11pt)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 14pt, weight: "bold")[MiSS - Laboratorium 4] \
  Krzysztof Nasuta, s193328 \
  Filip Dawidowski, s193433
]

= Dane z zadania

Plik `dataset0.mat`: zbiór uczący A ($K = 150$ punktów `xt`, `yt`, `ft`) i zbiór walidacyjny B ($Q = 300$ punktów `xv`, `yv`, `fv`). Obszar: $x in (0, 3)$, $y in (-3, 1)$. Wymagany błąd średni: $epsilon_"mean" < "0,05"$.

= Opis metody

*Interpolacja RBF.* Szukamy funkcji w postaci sumy $K$ funkcji radialnych o środkach w punktach zbioru A:

$ hat(f)(bold(x)) = sum_(j=1)^K a_j phi(norm(bold(x) - bold(x)_j)). $

Żądamy, aby $hat(f)(bold(x)_i) = f_i$ dla każdego punktu zbioru A. Daje to układ $K$ równań liniowych:

$ bold(Phi) bold(a) = bold(f), quad Phi_(i, j) = phi(norm(bold(x)_i - bold(x)_j)). $

Macierz $bold(Phi)$ jest kwadratowa ($K times K$) i symetryczna. Zgodnie z wykładem nie liczymy $bold(Phi)^(-1)$ (`inv`). Układ rozwiązujemy funkcją `scipy.linalg.solve` z opcją `assume_a="sym"` (rozkład dla macierzy symetrycznych z LAPACK).

*Funkcje bazowe* (z wykładu), $beta$ to parametr kształtu:

$ phi_"gauss" (r) = e^(-(beta r)^2), quad
  phi_"MQ" (r) = sqrt(1 + (beta r)^2), quad
  phi_"IQ" (r) = 1 / (1 + (beta r)^2). $

*Ocena modelu.* Wartości modelu w punktach zbioru B liczymy jednym iloczynem macierz-wektor $hat(bold(f))' = bold(Phi)_(B A) bold(a)$, gdzie $(Phi_(B A))_(j, i) = phi(norm(bold(x)'_j - bold(x)_i))$. Błędy:

$ epsilon_"max" = max_j abs(f'_j - hat(f)(bold(x)'_j)), quad
  epsilon_"mean" = 1 / Q sum_(j=1)^Q abs(f'_j - hat(f)(bold(x)'_j)). $

*Dobór $beta$.* Dla każdej funkcji bazowej sprawdzamy 200 wartości $beta in [10^(-0,5), 10^(1,5)]$ (skala logarytmiczna). Wybieramy $beta$ z najmniejszym $epsilon_"mean"$ i dodatkowo obserwujemy $epsilon_"max"$ oraz współczynnik uwarunkowania $kappa(bold(Phi)) = sigma_max \/ sigma_min$.

*Wydajność.* Macierze odległości $norm(bold(x)_i - bold(x)_j)$ liczymy raz (`cdist`), bez pętli. Dla każdego $beta$ obliczamy tylko $phi$ na gotowej macierzy, rozwiązujemy układ i wykonujemy jeden iloczyn macierz-wektor. Wszystkie te operacje wykonują biblioteki BLAS/LAPACK.

= Wykresy

#figure(image("sweep.png", width: 100%), caption: [Błędy $epsilon_"mean"$, $epsilon_"max"$ na zbiorze B (po lewej) i uwarunkowanie macierzy $bold(Phi)$ (po prawej) w funkcji $beta$.])

#figure(image("surface_multiquadric.png", width: 75%), caption: [Odtworzona powierzchnia terenu: RBF multiquadric, $beta = "0,917"$. Czerwone punkty to zbiór A.])

#figure(image("surface_gaussian.png", width: 75%), caption: [Odtworzona powierzchnia terenu: RBF gaussowska, $beta = "1,268"$.])

#figure(image("surface_inverse_quadric.png", width: 75%), caption: [Odtworzona powierzchnia terenu: RBF inverse quadric, $beta = "0,679"$.])

= Wyniki

#figure(
  table(
    columns: 6,
    align: center,
    table.header[*RBF*][$beta$][$epsilon_"mean"$][$epsilon_"max"$][$kappa(bold(Phi))$][*czas*],
    [gaussowska], ["1,268"], ["0,0036"], ["0,153"], [$7 dot.op 10^11$], ["1,2" ms],
    [multiquadric], ["0,917"], ["0,0005"], ["0,009"], [$2 dot.op 10^11$], ["0,9" ms],
    [inverse quadric], ["0,679"], ["0,0008"], ["0,021"], [$7 dot.op 10^10$], ["0,8" ms],
  ),
  caption: [Najlepsze wyniki dla każdej funkcji bazowej. Czas obejmuje obliczenie macierzy odległości, rozwiązanie układu i obliczenie modelu w punktach zbioru B.],
)

*Dokładność.* Wszystkie trzy funkcje bazowe spełniają warunek $epsilon_"mean" < "0,05"$. Najlepszy wynik daje multiquadric ($epsilon_"mean" = "0,0005"$, $epsilon_"max" = "0,009"$). Funkcja gaussowska ma najmniejszy zakres dobrych wartości $beta$ i największy błąd maksymalny.

*Wpływ $beta$.* Wyniki zgadzają się z wykładem. Duże $beta$ daje wąskie funkcje bazowe: macierz jest dobrze uwarunkowana, ale model jest mało dokładny między punktami. Gdy $beta$ maleje, błąd najpierw spada, a $kappa(bold(Phi))$ szybko rośnie. Poniżej optimum ($kappa gt.tilde 10^(15)$) układ jest tak źle uwarunkowany, że błędy zaokrągleń psują rozwiązanie i $epsilon_"max"$ rośnie chaotycznie. Najlepsze $beta$ leży tuż przed tym obszarem.

*Wydajność.* Dla $K = 150$ jedno dopasowanie z obliczeniem modelu w punktach zbioru B trwa poniżej 2 ms. Przegląd 600 wartości $beta$ (3 funkcje $times$ 200) zajmuje kilka sekund, głównie przez liczenie $kappa(bold(Phi))$ z rozkładu SVD.
