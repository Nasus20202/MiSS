# MiSS

Modelowanie i symulacja systemów | PG

| Lab | Temat | Kod | Raport | Wyprowadzenia |
| --- | --- | --- | --- | --- |
| 1 | Ruch ciała w jednorodnym polu grawitacyjnym | [lab1.m](Lab1/lab1.m) | [lab1.pdf](Lab1/lab1.pdf) | [raport](Lab1/lab1.pdf) |
| 2 | Odbicia ciała od powierzchni | [lab2.py](Lab2/lab2.py) | [lab2.pdf](Lab2/lab2.pdf) | [raport](Lab2/lab2.pdf) |
| 3 | Równanie falowe, drgania struny | [lab3.py](Lab3/lab3.py) | [lab3.pdf](Lab3/lab3.pdf) | [wyprowadzenie.pdf](Lab3/wyprowadzenie.pdf) |
| 4 | Interpolacja radialnymi funkcjami bazowymi (RBF) | [lab4.py](Lab4/lab4.py) | [lab4.pdf](Lab4/lab4.pdf) | [README](Lab4/README.md) |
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

Lab 4 mierzy czas dla coraz większych siatek, aż jedno dopasowanie przekroczy 60 s albo zabraknie pamięci, więc działa kilka minut.

## Do uzupełnienia

Laby 4 i 5 używają przykładów z wykładu. Funkcję i całkę od prowadzącego trzeba wstawić w miejscach `TODO` na początku `lab4.py` i `lab5.py`.
