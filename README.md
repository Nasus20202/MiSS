# MiSS

Modelowanie i symulacja systemów | PG

| Lab | Temat | Kod | Raport | Wyprowadzenia |
| --- | --- | --- | --- | --- |
| 1 | Ruch ciała w jednorodnym polu grawitacyjnym | [lab1.m](Lab1/lab1.m) | [lab1.pdf](Lab1/lab1.pdf) | [raport](Lab1/lab1.pdf) |
| 2 | Odbicia ciała od powierzchni | [lab2.py](Lab2/lab2.py) | [lab2.pdf](Lab2/lab2.pdf) | [raport](Lab2/lab2.pdf) |
| 3 | Równanie falowe, drgania struny | [lab3.py](Lab3/lab3.py) | [lab3.pdf](Lab3/lab3.pdf) | [wyprowadzenie.pdf](Lab3/wyprowadzenie.pdf) |
| 4 | Interpolacja radialnymi funkcjami bazowymi (RBF) | [rbf.py](Lab4/rbf.py), [lab4.py](Lab4/lab4.py) | [lab4.pdf](Lab4/lab4.pdf) | [README](Lab4/README.md) |
| 5 | Całkowanie metodą Monte Carlo | [lab5.py](Lab5/lab5.py) | [lab5.pdf](Lab5/lab5.pdf) | [README](Lab5/README.md) |

## Uruchomienie

Lab 1 wymaga MATLAB-a, pozostałe Pythona:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python Lab4/lab4.py
typst compile Lab4/lab4.typ
```

Skrypty zapisują wykresy w swoich folderach. Laby 4 i 5 zapisują też `results.json`, z którego raport bierze wyniki, więc po uruchomieniu skryptu wystarczy ponownie skompilować plik `.typ`.

W Lab 4 `rbf.py` zawiera samą interpolację (zadanie 1). Uruchomiony osobno sprawdza, czy interpolant odtwarza dane w węzłach. Lab 4 szuka największej siatki, której dopasowanie mieści się w 120 s i w pamięci: podwaja N, a potem szuka binarnie. Działa kilkanaście minut.

## Do uzupełnienia

Lab 5 używa przykładu z wykładu. Całkę od prowadzącego trzeba wstawić w miejscu `TODO` na początku `lab5.py`.
