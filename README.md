# Trabalho 2 — Equação de Helmholtz (Grupo 2)

O programa resolve

```text
∇²u + k²u = 0 em Ω = [0,1]²
u = g em ∂Ω
```

com a condição de contorno do **Grupo 2**:

```text
g(x,y) = Σ cos(k (x cos(θi) + y sin(θi)))
θ1 = π/16, θ2 = π/8, θ3 = 3π/16
```

## Métodos implementados

- `P1`: diferenças finitas centradas clássicas de segunda ordem, estêncil de 5 pontos.
- `P2`: método completo centrado em diferenças finitas com 9 pontos e Laplaciano
  de 9 pontos (CCFDM-9p-L9p), com coeficientes dependentes de `kh`.

O P2 segue a versão simétrica do artigo
["Complete centered finite difference method for Helmholtz equation"](https://doi.org/10.1590/0001-3765202420240522)
(equações 79–92). Seus coeficientes são normalizados para que a soma dos nove
pesos seja `k²` e são determinados pela dispersão nula nas direções `π/16` e
`3π/16`. Essa normalização equivale a uma reescala do estêncil homogêneo do
artigo. Para valores de `kh` em que essa normalização é indeterminada, o
programa informa um erro.

As condições de contorno são impostas diretamente nos nós da fronteira. O sistema
linear esparso é resolvido por BiCGSTAB com precondicionamento diagonal. Em caso
de breakdown ou de resíduo real acima da tolerância, o programa informa a troca
e resolve o sistema por transformada seno discreta, válida para estes estênceis
uniformes. O fallback também verifica o resíduo real e informa falha para
sistemas singulares ou quando a tolerância não é atingida. O limite `--max-it`
aplica-se ao BiCGSTAB; sua não convergência não aciona o fallback.

## Compilação no Windows

Se o VS Code sublinhar os `#include` como erro, selecione a configuração
`Windows-MSYS2-UCRT64` no comando **C/C++: Select IntelliSense Configuration**.
O arquivo `.vscode/c_cpp_properties.json` já aponta para o `g++` MSYS2 instalado
em `C:\msys64\ucrt64\bin\g++.exe`.

Com CMake:

```powershell
cmake -S . -B build
cmake --build build --config Release
```

Ou diretamente com MinGW:

```powershell
g++ -std=c++17 -O2 -Wall -Wextra -pedantic main.cpp -o helmholtz.exe
```

Para verificar o fallback:

```powershell
g++ -std=c++17 -O2 -I . tests\solver_test.cpp -o solver_test.exe
.\solver_test.exe
```

## Execução

Os valores padrão são as malhas `20,40,80` e `k=1,20,40,100`:

```powershell
.\build\Release\helmholtz.exe
```

Para um teste rápido:

```powershell
.\build\Release\helmholtz.exe --grids=20 --k=1 --output=resultados_teste
```

Opções:

```text
--grids=20,40,80       pontos por lado de cada malha
--k=1,20,40,100        números de onda
--method=p1|p2|both    método a executar
--output=resultados    diretório de saída
--max-it=20000         máximo de iterações do BiCGSTAB
--tol=1e-10            tolerância do resíduo relativo
```

No PowerShell, passe a lista de `k` entre aspas para evitar conversões pelo shell,
por exemplo: `'--k=1,1.1,1.9'`.

## Arquivos gerados

- `normas.csv`: `L²`, `ℓ²`, `L¹`, `H¹`, `H2_com_laplaciano`,
  `H1_semi`, `H2_semi` e `H∞` do erro para cada combinação. As colunas
  finais com sufixo `_rel` são essas normas divididas pela norma correspondente
  da solução exata, `||u_h - u|| / ||u||`. A coluna `solucionador`
  indica `BiCGSTAB` ou `seno`; `iteracoes` conta apenas as iterações do BiCGSTAB.
  `residuo_relativo` é calculado diretamente como `||b - Ax||₂ / ||b||₂`.
- `*_solucao.csv`: coordenadas, solução numérica, solução exata e erro; pode ser
  usado para gráficos 2D/3D.
- `*_secoes.csv`: valores nas seções `x=0.5` e `y=0.5`, conforme o enunciado.

Os nomes dos arquivos preservam o valor de `k`, inclusive valores decimais ou
em notação científica, com precisão suficiente para recuperar o `double`; por
exemplo, `p1_n20_k1.5_solucao.csv`. Arquivos gerados
por versões anteriores com `k` decimal foram nomeados com a parte inteira e
devem ser gerados novamente.

As normas são calculadas discretamente. `L²` usa a soma dos erros quadráticos
ponderada pela área da malha; `ell2` é a norma euclidiana dos erros nodais, sem
ponderação. `H1_semi` é a norma discreta do gradiente do erro e `H2_semi` usa
as derivadas discretas de segunda ordem `xx`, `xy` e `yy`, com a derivada mista
contada duas vezes (`u_xy` e `u_yx`): `uxx² + 2 uxy² + uyy²`. As derivadas são avaliadas nos nós interiores e ponderadas por `h²`.
`H¹` combina `L²` com `H1_semi`. A coluna `H2_com_laplaciano` preserva a
medida anterior, que combina `H¹` com a norma discreta do Laplaciano; ela não
representa a norma completa de `H²`.

## P3 — geração dos gráficos

Recomenda-se Python para esta etapa: o C++ fica concentrado na solução numérica
e o Python facilita a criação dos gráficos 2D/3D. Instale as dependências:

```powershell
py -3.13 -m pip install -r requirements-graficos.txt
```

Depois de executar o C++, gere os gráficos de todas as malhas, métodos e valores
de `k` encontrados em `resultados`:

```powershell
py -3.13 plot_resultados.py --input=resultados --output=graficos
```

Para cada combinação, o script cria:

- um PNG 3D com solução numérica, solução exata e erro;
- um PNG 2D com as seções `x=0.5` e `y=0.5`.
