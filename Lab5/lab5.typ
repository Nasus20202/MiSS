#set page(paper: "a4", margin: 1.5cm)
#set text(lang: "pl", size: 11pt)
#set heading(numbering: "1.")

// Wszystkie liczby pochodzą z results.json, który zapisuje lab5.py.
#let d = json("results.json")
#let num(x, n: 6) = str(calc.round(float(x), digits: n)).replace(".", ",")
#let sci(x, n: 1) = {
  if x == 0 { return $0$ }
  let e = calc.floor(calc.log(calc.abs(x)))
  let m = calc.round(x / calc.pow(10.0, e), digits: n)
  if m >= 10 { m = m / 10; e = e + 1 }
  $#num(m, n: n) dot.op 10^#e$
}
#let pow10(n) = $10^#calc.round(calc.log(n))$
#let last = d.rows.last()

#align(center)[
  #text(size: 14pt, weight: "bold")[MiSS - Laboratorium 5] \
  Krzysztof Nasuta, s193328 \
  Filip Dawidowski, s193433
]

= Dane z zadania

// TODO: całka i obszar podane przez prowadzącego (zmienić dane na początku lab5.py). Teraz: przykład z wykładu, slajd 8.
Obliczamy całkę, której wartość dokładną znamy z funkcji pierwotnej:

$ V = #eval(d.integral, mode: "math") approx #num(d.exact, n: 10). $

Obszar: $#eval(d.domain, mode: "math")$, $abs(Omega) = #num(d.volume)$. Ograniczenie funkcji podcałkowej z góry: $#eval(d.bound, mode: "math")$.

= Opis metod

*Hit and miss.* Losujemy $N$ punktów $(bold(x)_i, y_i)$ z rozkładem jednostajnym w prostopadłościanie $Omega times [0, h]$ i liczymy trafienia pod wykres, czyli $N_b = \#{i : y_i < f(bold(x)_i)}$. Metoda wymaga $0 <= f <= h$ w całym obszarze, co program sprawdza.

$ hat(V)_"HM" = abs(Omega) dot.op h dot.op N_b / N, quad
  sigma_"HM" = sqrt(V (abs(Omega) h - V)) / sqrt(N). $

*Wartość średnia.* Losujemy $N$ punktów $bold(x)_i$ z rozkładem jednostajnym w $Omega$ i szacujemy średnią wartość funkcji:

$ hat(V)_"MV" = abs(Omega) dot.op 1 / N sum_(i=1)^N f(bold(x)_i), quad
  sigma_"MV" = abs(Omega) sigma_f / sqrt(N). $

Wzór na $sigma_"HM"$ wynika z tego, że $N_b$ ma rozkład dwumianowy z prawdopodobieństwem $p = V \/ (abs(Omega) h)$. W obu metodach błąd maleje jak $N^(-1\/2)$: dziesięć razy mniejszy błąd wymaga stu razy większego $N$.

*Błąd.* Błąd pojedynczego przebiegu jest zmienną losową, więc dla każdego $N$ wykonujemy $R = #d.repeats$ niezależnych przebiegów i podajemy błąd średniokwadratowy $E_"RMS" = sqrt(1/R sum_r (hat(V)_r - V)^2)$.

*Wydajność.* Losowanie i obliczanie $f$ są wektorowe (NumPy). Próby przetwarzamy w paczkach po $2^16$, które mieszczą się w pamięci podręcznej procesora. Zużycie pamięci nie zależy od $N$, więc program działa dla dowolnego całkowitego $N >= 1$. Próby dzielimy między wątki, a każdy wątek ma własny, niezależny strumień liczb losowych (`Generator.spawn`, PCG64).

= Wyniki

#figure(image("convergence.png", width: 85%), caption: [Błąd bezwzględny w funkcji $N$ (skala log-log). Jasne kropki: pojedyncze przebiegi, linie ciągłe: $E_"RMS"$, linie przerywane: nachylenie $N^(-1\/2)$.])

#figure(
  table(
    columns: 7,
    align: center,
    table.header[$N$][$hat(V)_"HM"$][$E_"RMS"$ HM][czas HM [s]][$hat(V)_"MV"$][$E_"RMS"$ MV][czas MV [s]],
    ..d.rows.map(r => (
      pow10(r.n), num(r.hm.value), sci(r.hm.rmse), sci(r.hm.time), num(r.mv.value), sci(r.mv.rmse), sci(r.mv.time),
    )).flatten(),
  ),
  caption: [$hat(V)$ z pierwszego przebiegu, $E_"RMS"$ i średni czas jednego przebiegu z #d.repeats przebiegów. Ziarno: #d.seed.],
)

*Zbieżność.* Błąd obu metod maleje zgodnie z nachyleniem $N^(-1\/2)$.

#let ratio = d.sigma_hm / d.sigma_mv
*Porównanie metod.* Teoretyczny błąd hit and miss wynosi $#num(d.sigma_hm, n: 2) \/ sqrt(N)$, a metody wartości średniej $#num(d.sigma_mv, n: 2) \/ sqrt(N)$. Stosunek błędów wynosi więc #num(ratio, n: 1) i nie zależy od $N$. Aby osiągnąć ten sam błąd, hit and miss potrzebuje około #num(ratio * ratio, n: 0) razy więcej prób. Zmierzony stosunek $E_"RMS"$ to od #num(calc.min(..d.rows.map(r => r.hm.rmse / r.mv.rmse)), n: 1) do #num(calc.max(..d.rows.map(r => r.hm.rmse / r.mv.rmse)), n: 1). Rozrzut wynika ze skończonej liczby przebiegów.

*Czas.* Na procesorze #d.cpu (liczba wątków: #d.workers) jeden przebieg dla $N = #pow10(last.n)$ trwa #num(last.hm.time, n: 2) s (hit and miss) i #num(last.mv.time, n: 2) s (wartość średnia). Hit and miss jest wolniejsza, bo losuje dodatkową współrzędną $y$ i porównuje ją z $f$.
