import os
import numpy as np


def ler_xyz(caminho):
    """Lê um arquivo .xyz e devolve lista de (símbolo, x, y, z)."""
    with open(caminho) as f:
        linhas = f.read().splitlines()
    n = int(linhas[0])
    atoms = []
    for linha in linhas[2:2 + n]:
        s, x, y, z = linha.split()[:4]
        atoms.append((s, float(x), float(y), float(z)))
    return atoms


def escrever_xyz(caminho, atoms, comentario=""):
    """Escreve a lista de átomos em um arquivo .xyz."""
    with open(caminho, "w") as f:
        f.write(f"{len(atoms)}\n{comentario}\n")
        for s, x, y, z in atoms:
            f.write(f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}\n")


def reorient(atoms, iPt, iAx, iEq):
    X = np.array([a[1:] for a in atoms], float)
    X -= X[iPt]                                  # átomo central na origem
    z = X[iAx] / np.linalg.norm(X[iAx])          # z no ligante axial
    x = X[iEq] - np.dot(X[iEq], z) * z           # x no ligante equatorial
    nx = np.linalg.norm(x)
    if nx < 1e-6:
        raise ValueError("O átomo do eixo x está alinhado com o do eixo z; escolha outro.")
    x /= nx
    y = np.cross(z, x)
    R = np.vstack([x, y, z])
    return [(a[0], *(R @ r)) for a, r in zip(atoms, X)]


def pedir_arquivo():
    while True:
        caminho = input("Arquivo .xyz de entrada: ").strip().strip("'\"")
        if os.path.isfile(caminho):
            return caminho
        print(f"  Arquivo não encontrado: {caminho}")


def pedir_linha(msg, n, proibidos=()):
    """Pede o número da linha do átomo (1 = primeiro átomo) e devolve índice 0-based."""
    while True:
        txt = input(msg).strip()
        try:
            k = int(txt)
        except ValueError:
            print("  Digite um número inteiro.")
            continue
        if not 1 <= k <= n:
            print(f"  Escolha entre 1 e {n}.")
        elif k - 1 in proibidos:
            print("  Esse átomo já foi usado; escolha outro.")
        else:
            return k - 1


# ====== Entrada ======
arquivo_in = pedir_arquivo()
base, ext = os.path.splitext(arquivo_in)
arquivo_out = f"{base}_re{ext or '.xyz'}"

atoms = ler_xyz(arquivo_in)
n = len(atoms)

print("\nÁtomos do arquivo:")
for i, (s, x, y, z) in enumerate(atoms, start=1):
    print(f"  {i:3d}  {s:2s} {x:10.5f} {y:10.5f} {z:10.5f}")
print()

iPt = pedir_linha("Linha do átomo na origem (0 0 0): ", n)
iAx = pedir_linha("Linha do átomo no eixo z: ", n, (iPt,))
iEq = pedir_linha("Linha do átomo no eixo x: ", n, (iPt, iAx))

# ====== Reorientação ======
try:
    novas = reorient(atoms, iPt, iAx, iEq)
except ValueError as e:
    raise SystemExit(f"\nErro: {e}")

escrever_xyz(arquivo_out, novas, "reorientada")

print("\nVerificação (origem em 0 0 0, eixo z só em z, eixo x no plano xz):")
for nome, i in (("Origem", iPt), ("Eixo z", iAx), ("Eixo x", iEq)):
    s, x, y, z = novas[i]
    print(f"  {nome:7s} (linha {i + 1}, {s}): {x:10.5f} {y:10.5f} {z:10.5f}")

print("\nPronto! Arquivo salvo em:", arquivo_out)