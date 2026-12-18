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
#let sec(x) = if x == none { [--] } else if x < 0.1 { sci(x) } else { num(x, n: 2) }
#let timing = d.timing.sorted(key: r => r.n)
#let limit = timing.filter(r => r.status == "ok").last()
#let next = timing.find(r => r.n == limit.n + 1)
#let measured = timing.filter(r => r.t_fit != none)
#let last = measured.last()
#let same = measured.filter(r => r.beta_h == last.beta_h)
#let status(s) = ("ok": "ok", "too slow": "za wolno", "no memory": "brak pamięci").at(s)

#align(center)[
  #text(size: 14pt, weight: "bold")[MiSS - Laboratorium 4] \
  Krzysztof Nasuta, s193328 \
  Filip Dawidowski, s193433
]

= Dane z zadania

Zestaw 1. Funkcja na obszarze $D = [0, 2] times [0, 3]$:

$ f(x, y) = sin(pi x) sin((2 pi) / 3 y) exp(-"0,35" x). $

Środki RBF to wszystkie $K = N^2$ punktów siatki $N times N$: $x_i = 2 i \/ (N - 1)$, $y_j = 3 j \/ (N - 1)$. Kroki siatki to $h_x = 2 \/ (N - 1)$ i $h_y = 3 \/ (N - 1)$. Jako $h$ bierzemy mniejszy krok $h_x$, bo najbliżsi sąsiedzi decydują o uwarunkowaniu. Ziarno generatora: #d.seed. Jednym generatorem losujemy kolejno dwa zbiory po $Q = #d.q$ punktów równomiernie na $D$: zbiór do strojenia $beta$ i zbiór testowy. Oba są stałe w całym ćwiczeniu.

= Opis metody

*Interpolacja.* Szukamy sumy $K$ funkcji Gaussa o środkach w punktach siatki:

$ s_beta (bold(x)) = sum_(i=1)^K a_i phi_beta (norm(bold(x) - bold(x)_i)_2), quad phi_beta (r) = e^(-(beta r)^2). $

Warunek $s_beta (bold(x)_i) = f(bold(x)_i)$ daje układ równań $bold(Phi) bold(a) = bold(F)$, gdzie $Phi_(i j) = phi_beta (norm(bold(x)_i - bold(x)_j)_2)$. Sprawdzenie na siatce $5 times 5$ dla $beta h = 1$: $max_i abs(s_beta (bold(x)_i) - F_i) = #sci(d.check)$, czyli dokładność maszynowa.

*Rozwiązanie układu.* Używamy `numpy.linalg.solve`, czyli eliminacji Gaussa z wyborem elementu głównego (rozkład LU).

*Błędy* w punktach $bold(q)_j$, dla $e_j = s_beta (bold(q)_j) - f(bold(q)_j)$:

$ E_"max" = max_j abs(e_j), quad E_"RMS" = sqrt(1 / Q sum_(j=1)^Q e_j^2). $

*Wiarygodność.* Dopasowanie uznajemy za wiarygodne, gdy solver nie zgłosił błędu, wyniki są skończone, a błąd w środkach $max_i abs(s_beta (bold(x)_i) - F_i)$ nie przekracza $10^(-8)$. Przy złym uwarunkowaniu wagi $a_i$ są bardzo duże, a z nimi rośnie błąd zaokrągleń w środkach.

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

#let plotted = d.tuning.find(r => r.n == d.plot_n)
#figure(image("surface.png", width: 62%), caption: [Interpolant $s_beta (x, y)$ dla $N = #plotted.n$, $beta = #num(plotted.beta)$ na siatce $201 times 301$. Czerwone punkty to środki RBF.])

*Wpływ $beta$.* Duże $beta$ to wąskie górki: interpolant opada między środkami i błąd jest duży. Małe $beta$ to szerokie górki: błąd maleje, ale macierz staje się źle uwarunkowana. Najlepsze $beta$ leży więc tuż przed granicą, za którą wyniki psują zaokrąglenia (poza $N = 5$).

*Wpływ $N$.* Przy stałym $beta h$ więcej punktów daje mniejszy błąd: dla $beta h = #num(last.beta_h, n: 2)$ RMS spada od #sci(same.first().rms) ($N = #same.first().n$) do #sci(limit.rms) ($N = #limit.n$).

*Strojenie a test.* Błędy RMS na obu zbiorach różnią się najwyżej o około 30%, więc wybór $beta$ nie dopasował się do konkretnych punktów zbioru strojącego.

#let failed = d.sweeps.filter(r => r.status == "solver failed")
#let inexact = d.sweeps.filter(r => r.status == "inaccurate")
#let lowest = inexact.sorted(key: r => r.rms).first()
*Problemy numeryczne.* Na #d.sweeps.len() dopasowań #if failed.len() > 0 [solver zgłosił macierz osobliwą #failed.len() razy, a ] else [solver ani razu nie zgłosił błędu, a ]#inexact.len() razy błąd w środkach przekroczył $10^(-8)$ i dopasowanie odrzuciliśmy. Część odrzuconych dopasowań miała mniejszy błąd RMS niż wybrane, np. dla $N = #lowest.n$, $beta h = #num(lowest.beta_h, n: 2)$: RMS #sci(lowest.rms) przy błędzie w środkach #sci(lowest.centre). Próg $10^(-8)$ jest więc ostrożny.

= Czas obliczeń i praktyczny limit

Procesor: #d.cpu, RAM: #num(d.ram_gib, n: 0) GiB. Oprogramowanie: #d.software. Budżet na jedno dopasowanie: #num(d.budget) s. Podajemy medianę powtórzeń: do 5 dla $t_"fit"$ (mniej, gdy ich łączny czas przekracza 20 s) i 5 dla $t_"err"$.

*Szukanie limitu.* Podwajamy $N$ (10, 20, 40, ...), aż dopasowanie przekroczy budżet albo nie zmieści się w pamięci. Potem szukamy binarnie między ostatnim udanym a pierwszym nieudanym $N$. Program nie alokuje macierzy, gdy macierz i jej kopia w solverze ($16 N^4$ B) zajęłyby ponad 80% dostępnej pamięci.

*Parametr $beta$.* Zaczynamy od ostatniego wybranego $beta h = #num(d.tuning.last().beta_h)$. Gdy błąd w środkach przekracza $10^(-8)$, zwiększamy $beta h$ $sqrt(2)$ razy i zostawiamy tę wartość dla kolejnych prób. Użyte $beta h$ podaje tabela.

#figure(
  text(size: 10pt, table(
    columns: 8,
    align: center,
    table.header[$N$][$K$][$beta h$][$t_"fit"$ [s]][powt.][$t_"err"$ [s]][RMS test][status],
    ..timing.map(r => (
      [#r.n], [#r.k], num(r.beta_h, n: 2), sec(r.t_fit), [#r.reps], sec(r.t_err),
      if r.rms == none [--] else { sci(r.rms) }, status(r.status),
    )).flatten(),
  )),
  caption: [Czas dopasowania i oceny błędu, w kolejności $N$.],
)

#figure(image("timing.png", width: 78%), caption: [Czas w funkcji $K$ i przewidywane nachylenia.])

*Złożoność.* Złożenie macierzy kosztuje $O(K^2) = O(N^4)$, rozwiązanie układu $O(K^3) = O(N^6)$, a ocena błędu $O(Q K) = O(N^2)$ przy stałym $Q$. Dwukrotne zwiększenie $N$ oznacza więc 16 razy więcej pamięci, około 64 razy dłuższe rozwiązywanie układu i 4 razy dłuższą ocenę błędu. Dla dużych $K$ pomiary $t_"fit"$ zbliżają się do nachylenia $K^3$. Dla małych $K$ wzrost jest wolniejszy, bo znaczący udział ma składanie macierzy i stały narzut wywołań.

*Limit.* Największe $N$ w budżecie to *$N = #limit.n$* ($K = #limit.k$): $t_"fit" = #num(limit.t_fit, n: 1)$ s, RMS na zbiorze testowym #sci(limit.rms). Macierz z kopią w solverze zajmuje $16 N^4 = #num(16 * calc.pow(limit.n, 4) / 1e9, n: 1)$ GB.
#if next.status == "too slow" [
  Dla $N = #next.n$ dopasowanie trwało #num(next.t_fit, n: 1) s, więc ograniczeniem jest czas.
] else [
  Dla $N = #next.n$ zabrakło pamięci: potrzeba $16 N^4 = #num(16 * calc.pow(next.n, 4) / 1e9, n: 1)$ GB.
]

*Co obciąża procesor.* Rozkład LU w funkcji `fit`, $O(K^3)$:

```python
np.linalg.solve(phi, values)
```

Dla $N = 129$ ta linijka zajmuje 106,5 s, czyli 97% czasu dopasowania. Złożenie macierzy trwa 3,2 s.

*Co obciąża pamięć.* Macierz $K times K$, $O(K^2)$, tworzona w funkcji `rbf_matrix`:

```python
np.exp(-(beta**2) * cdist(a, b, "sqeuclidean"))
```

W pamięci są tu naraz dwie macierze: kwadraty odległości z `cdist` i wynik `np.exp`. Tyle samo potrzebuje potem `solve` ($bold(Phi)$ i jej kopia do rozkładu LU). Dla $N = 129$ szczyt w obu linijkach to około 4,5 GB. W osobnej próbie dla $N = 160$ z limitem 8 GB (potrzeba 10,5 GB) system przerwał program właśnie w `np.exp`, jeszcze przed `solve`.

= Pomysły na rozszerzenie limitu

Najpierw ogranicza nas czas rozkładu LU, a dopiero dla większych $N$ pamięć na dwie macierze $K times K$.

- *Podział obszaru na mniejsze części* z osobną interpolacją w każdej. Zmniejsza oba koszty: przy podziale na 4 równe części każda ma $K \/ 4$ punktów, więc LU jest łącznie około 16 razy tańszy, a pojedyncza macierz zajmuje 16 razy mniej pamięci. Trzeba jednak gładko połączyć części na granicach.
- *Szybszy algorytm rozwiązywania układu* niż LU, wykorzystujący to, że $bold(Phi)$ jest symetryczna. Skraca najdłuższy etap obliczeń, ale może być mniej odporny na złe uwarunkowanie.
- *Jedna macierz zamiast dwóch*: `np.exp` i solver mogą zapisywać wynik w miejscu starej macierzy, bez kopii. Pamięć spada o połowę ($8 N^4$ zamiast $16 N^4$ B), co pozwala na $N$ większe o około 19%. Nie skraca to jednak LU, a macierz $bold(Phi)$ zostaje zniszczona.
- *Niższa precyzja* (float32, float16, float8): mniej bajtów na liczbę, więc mniejsze macierze i szybszy LU. Kosztem jest dokładność (float64 ma około 16 cyfr, float32 około 7, float16 około 3), a przy złym uwarunkowaniu wynik szybko traci sens.
- *Mocniejszy sprzęt*: GPU przyspiesza LU, a więcej RAM pozwala zmieścić większe macierze. Czas nadal rośnie jak $N^6$, a pamięć jak $N^4$.
