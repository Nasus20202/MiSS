#set page(paper: "a4", margin: 1.5cm)
#set text(lang: "pl", size: 11pt)
#set heading(numbering: "1.")

// Wszystkie liczby pochodzą z results.json, który zapisuje lab4.py.
#let d = json("results.json")
#let num(x, n: 3) = str(calc.round(float(x), digits: n)).replace(".", ",")
#let sci(x, n: 1) = {
  if x == 0 { return $0$ }
  let e = calc.floor(calc.log(calc.abs(x)))
  let m = calc.round(x / calc.pow(10.0, e), digits: n)
  if m >= 10 { m = m / 10; e = e + 1 }
  $#num(m, n: n) dot.op 10^#e$
}
#let sec(x) = if x < 0.1 { sci(x) } else { num(x, n: 2) }
#let status(s) = (
  "ok": "ok", "ill-conditioned": "ostrzeżenie: źle uwarunkowana", "Cholesky failed": "błąd Cholesky'ego",
).at(s)
#let usable = d.timing.filter(r => r.reliable and r.t_fit <= d.budget)
#let limit = usable.last()
#let last = d.timing.last()

#align(center)[
  #text(size: 14pt, weight: "bold")[MiSS - Laboratorium 4] \
  Krzysztof Nasuta, s193328 \
  Filip Dawidowski, s193433
]

= Dane z zadania

// TODO: funkcja przydzielona przez prowadzącego (zmienić f i F_TYPST w lab4.py). Teraz: przykład z wykładu, slajd 28.
Funkcja na obszarze $D = [0, 1] times [0, 1]$:

$ f(x, y) = #eval(d.function, mode: "math"). $

Środki RBF to wszystkie $K = N^2$ punktów siatki $N times N$ o kroku $h = 1 \/ (N - 1)$. Ziarno generatora: #d.seed. Jednym generatorem losujemy kolejno dwa zbiory po $Q = #d.q$ punktów: zbiór do strojenia $beta$ i zbiór testowy. Oba są stałe w całym ćwiczeniu.

= Opis metody

*Interpolacja.* Szukamy sumy $K$ funkcji Gaussa o środkach w punktach siatki:

$ s_beta (bold(x)) = sum_(i=1)^K a_i phi_beta (norm(bold(x) - bold(x)_i)_2), quad phi_beta (r) = e^(-(beta r)^2). $

Warunek $s_beta (bold(x)_i) = f(bold(x)_i)$ daje układ równań $bold(Phi) bold(a) = bold(F)$, gdzie $Phi_(i j) = phi_beta (norm(bold(x)_i - bold(x)_j)_2)$.

*Rozwiązanie układu.* Macierz $bold(Phi)$ jest symetryczna i dodatnio określona, więc używamy rozkładu Cholesky'ego. Jest to solver bezpośredni, około dwa razy tańszy od LU. Nie liczymy macierzy odwrotnej. Elementy mniejsze niż $10^(-30)$ zerujemy: są dużo poniżej dokładności obliczeń, a ich iloczyny to liczby zdenormalizowane, które kilkukrotnie spowalniają solver.

*Błędy* w punktach $bold(q)_j$, dla $e_j = s_beta (bold(q)_j) - f(bold(q)_j)$:

$ E_"max" = max_j abs(e_j), quad E_"RMS" = sqrt(1 / Q sum_(j=1)^Q e_j^2). $

*Wiarygodność.* Dopasowanie uznajemy za wiarygodne, gdy rozkład się powiódł, wyniki są skończone, a błąd w środkach nie przekracza $10^(-8)$. Osobno zapisujemy ostrzeżenie, gdy oszacowanie $1 \/ kappa(bold(Phi))$ jest mniejsze od precyzji maszynowej.

*Dobór $beta$.* Dla każdego $N$ sprawdzamy $beta h in {"0,25"; "0,5"; 1; 2; 4}$, a potem 17 wartości rozłożonych logarytmicznie od połowy do dwukrotności najlepszej z nich (zakresy dla kolejnych $N$: #d.tuning.map(t => { let b = d.sweeps.filter(r => r.n == t.n).slice(0, 5).filter(r => r.reliable).sorted(key: r => r.rms).first().beta_h; [$N = #t.n$: #num(b / 2)--#num(b * 2)] }).join("; ")). Wybieramy wiarygodne dopasowanie z najmniejszym $E_"RMS"$ na zbiorze do strojenia. Zbioru testowego używamy dopiero po wyborze $beta$.

= Dokładność

#figure(
  table(
    columns: 8,
    align: center,
    table.header[$N$][$K$][$beta$][$beta h$][RMS strojenie][RMS test][max test][błąd w środkach],
    ..d.tuning.map(r => (
      [#r.n], [#r.k], num(r.beta), num(r.beta_h), sci(r.rms), sci(r.test_rms), sci(r.test_max), sci(r.centre),
    )).flatten(),
  ),
  caption: [Wybrane $beta$ i błędy dla każdej siatki.],
)

#figure(image("tuning.png", width: 78%), caption: [Błąd RMS na zbiorze do strojenia w funkcji $beta h$. Kropki: dopasowania wiarygodne, krzyżyki: odrzucone z powodu błędu w środkach. Brak punktu oznacza, że rozkład Cholesky'ego się nie powiódł.])

#let plotted = d.tuning.find(r => r.n == d.plot_n)
#figure(image("surface.png", width: 62%), caption: [Interpolant $s_beta (x, y)$ dla $N = #plotted.n$, $beta = #num(plotted.beta)$ na siatce $201 times 201$. Czerwone punkty to środki RBF.])

// Sprawdzić ten komentarz po zmianie funkcji f.
*Wpływ $beta$.* Duże $beta$ daje wąskie funkcje bazowe: układ jest dobrze uwarunkowany, ale między środkami interpolant opada i błąd jest duży. Mniejsze $beta$ daje gładszy interpolant i mniejszy błąd, ale wiersze $bold(Phi)$ stają się prawie jednakowe i uwarunkowanie szybko rośnie. Najlepsze $beta$ leży blisko granicy, za którą rozkład zawodzi. Wyjątkiem jest $N = 5$, gdzie minimum leży wewnątrz zakresu wiarygodnych $beta$.

*Wpływ $N$.* Przy stałym $beta h <= 1$ błąd maleje ze wzrostem $N$. Błąd dla najlepszego $beta$ nie maleje jednak monotonicznie, bo dla większych $N$ uwarunkowanie nie pozwala użyć tak małego $beta h$. Dokładność ogranicza więc arytmetyka podwójnej precyzji, a nie liczba punktów.

*Strojenie a test.* Błędy RMS na obu zbiorach są prawie równe, więc wybór $beta$ nie dopasował się do konkretnych punktów zbioru strojącego.

#let failed = d.sweeps.filter(r => r.status == "Cholesky failed")
#let warned = d.sweeps.filter(r => r.status == "ill-conditioned")
#let inexact = d.sweeps.filter(r => r.rms != none and not r.reliable)
*Problemy numeryczne.* Na #d.sweeps.len() dopasowań rozkład nie powiódł się #failed.len() razy, ostrzeżenie o uwarunkowaniu pojawiło się #warned.len() razy, a #inexact.len() dopasowania odrzucono z powodu błędu w środkach.

= Czas obliczeń i praktyczny limit

Procesor: #d.machine.cpu, RAM: #num(d.machine.ram_gib, n: 1) GiB. Python #d.machine.python, NumPy #d.machine.numpy, SciPy #d.machine.scipy. Podajemy medianę powtórzeń: do 5 dla $t_"fit"$ (mniej, gdy ich łączny czas przekracza 20 s) i 5 dla $t_"err"$. Dla $N > #d.tuning.last().n$ używamy ostatniego wybranego $beta h = #num(d.tuning.last().beta_h)$.

#figure(
  text(size: 10pt, table(
    columns: 8,
    align: center,
    table.header[$N$][$K$][$beta$][$t_"fit"$ [s]][powt.][$t_"err"$ [s]][RMS test][status],
    ..d.timing.map(r => (
      [#r.n], [#r.k], num(r.beta, n: 2), sec(r.t_fit), [#r.reps], sec(r.t_err), sci(r.rms),
      status(r.status) + if not r.reliable { " (niewiarygodne)" },
    )).flatten(),
  )),
  caption: [Czas dopasowania i oceny błędu.],
)

#figure(image("timing.png", width: 78%), caption: [Czas w funkcji $K$ i przewidywane nachylenia.])

*Złożoność.* Złożenie macierzy kosztuje $O(K^2) = O(N^4)$, rozwiązanie układu $O(K^3) = O(N^6)$, a ocena błędu $O(Q K) = O(N^2)$ przy stałym $Q$. Dwukrotne zwiększenie $N$ oznacza więc 16 razy więcej pamięci, około 64 razy dłuższe rozwiązywanie układu i 4 razy dłuższą ocenę błędu. Dla dużych $K$ pomiary $t_"fit"$ zbliżają się do nachylenia $K^3$. Dla małych $K$ wzrost jest wolniejszy, bo znaczący udział ma składanie macierzy i stały narzut wywołań.

*Limit.* Przyjmujemy budżet #num(d.budget) s na jedno dopasowanie. Największe $N$ w budżecie to *$N = #limit.n$* ($K = #limit.k$): $t_"fit" = #num(limit.t_fit, n: 1)$ s, błąd w środkach #sci(limit.centre), RMS na zbiorze testowym #sci(limit.rms). Sama macierz zajmuje $8 N^4 = #num(8 * calc.pow(limit.n, 4) / 1e9, n: 2)$ GB.
#if d.stop.reason == "time" [
  Kolejną próbę, $N = #d.stop.n$, ograniczył czas: #num(d.stop.t, n: 1) s. Macierz ($#num(8 * calc.pow(d.stop.n, 4) / 1e9, n: 2)$ GB) mieściła się w pamięci.
] else if d.stop.reason == "memory" [
  Kolejną próbę, $N = #d.stop.n$, ograniczyła pamięć: potrzeba około #num(d.stop.need_gb, n: 1) GB, a wolne było #num(d.stop.free_gb, n: 1) GB.
]
Sprawdzaliśmy tylko wartości $N$ z tabeli, więc dokładna granica leży między tymi dwiema.

= Pomysły na rozszerzenie limitu

- *Funkcje bazowe o zwartym nośniku* (np. Wendlanda): macierz jest rzadka, co zmniejsza pamięć i czas rozwiązania. Kosztem jest mniejsza dokładność przy małym promieniu nośnika.
- *Podział obszaru* (partition of unity): wiele małych układów zamiast jednego dużego, więc znika koszt $O(K^3)$. Trzeba dobrać zakładki i wagi łączące fragmenty.
- *Struktura siatki*: funkcja Gaussa rozdziela się na czynniki zależne od $x$ i $y$, więc na regularnej siatce $bold(Phi) = bold(A) times.o bold(A)$, gdzie $bold(A)$ ma rozmiar $N times N$. Wystarczy rozłożyć $bold(A)$, co kosztuje $O(N^3)$ i $O(N^2)$ pamięci. Metoda działa tylko dla siatki regularnej.
- *Metoda iteracyjna (CG) bez przechowywania macierzy*: usuwa ograniczenie pamięci. Przy złym uwarunkowaniu wymaga dobrego prekondycjonera.
- *GPU lub więcej rdzeni*: skraca czas rozkładu, ale nie zmienia rzędu $O(K^3)$, a pamięć GPU jest zwykle mniejsza.
