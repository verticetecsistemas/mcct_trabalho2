"""Gera os gráficos solicitados no P3 a partir dos CSVs do programa C++."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # Permite gerar PNGs sem abrir uma janela do VS Code.
import matplotlib.pyplot as plt
import numpy as np


def read_solution(filename: Path) -> tuple[np.ndarray, ...]:
    with filename.open(newline="", encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    if not rows:
        raise ValueError(f"Arquivo vazio: {filename}")

    x = np.array([float(row["x"]) for row in rows])
    y = np.array([float(row["y"]) for row in rows])
    numerical = np.array([float(row["numerica"]) for row in rows])
    exact = np.array([float(row["exata"]) for row in rows])
    coordinates_x = np.unique(x)
    coordinates_y = np.unique(y)
    shape = (len(coordinates_y), len(coordinates_x))
    return (
        x.reshape(shape),
        y.reshape(shape),
        numerical.reshape(shape),
        exact.reshape(shape),
    )


def read_sections(filename: Path) -> tuple[np.ndarray, ...]:
    with filename.open(newline="", encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    if not rows:
        raise ValueError(f"Arquivo vazio: {filename}")
    coordinate = np.array([float(row["coordenada"]) for row in rows])
    x_numerical = np.array(
        [float(row["secao_x_0.5_numerica"]) for row in rows]
    )
    x_exact = np.array([float(row["secao_x_0.5_exata"]) for row in rows])
    y_numerical = np.array(
        [float(row["secao_y_0.5_numerica"]) for row in rows]
    )
    y_exact = np.array([float(row["secao_y_0.5_exata"]) for row in rows])
    return coordinate, x_numerical, x_exact, y_numerical, y_exact


def parse_filename(filename: Path) -> tuple[str, int, str]:
    parts = filename.stem.split("_")
    if (
        len(parts) != 4
        or not parts[0]
        or not parts[1].startswith("n")
        or not parts[2].startswith("k")
        or parts[3] != "solucao"
    ):
        raise ValueError(f"Nome de arquivo inválido: {filename}")
    wave_number = parts[2][1:]
    if not math.isfinite(float(wave_number)):
        raise ValueError(f"Número de onda inválido no arquivo: {filename}")
    return parts[0], int(parts[1][1:]), wave_number


def plot_surface(
    filename: Path, output_directory: Path, method: str, grid: int, wave_number: str
) -> None:
    x, y, numerical, exact = read_solution(filename)
    error = numerical - exact
    figure = plt.figure(figsize=(16, 5))
    surfaces = (
        (numerical, "Solução numérica"),
        (exact, "Solução exata"),
        (error, "Erro numérico"),
    )
    for position, (values, title) in enumerate(surfaces, start=1):
        axes = figure.add_subplot(1, 3, position, projection="3d")
        surface = axes.plot_surface(x, y, values, cmap="viridis", edgecolor="none")
        axes.set_xlabel("x")
        axes.set_ylabel("y")
        axes.set_zlabel("u")
        axes.set_title(title)
        figure.colorbar(surface, ax=axes, shrink=0.65, pad=0.1)
    figure.suptitle(f"{method.upper()} | malha {grid} | k={wave_number}")
    figure.tight_layout()
    figure.savefig(
        output_directory / f"{method}_n{grid}_k{wave_number}_3D.png",
        dpi=180,
    )
    plt.close(figure)


def plot_sections(
    filename: Path, output_directory: Path, method: str, grid: int, wave_number: str
) -> None:
    coordinate, x_numerical, x_exact, y_numerical, y_exact = read_sections(filename)
    figure, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    axes[0].plot(coordinate, x_exact, "k--", label="exata")
    axes[0].plot(coordinate, x_numerical, "b-", label="numérica")
    axes[0].set_title("Seção x=0.5")
    axes[1].plot(coordinate, y_exact, "k--", label="exata")
    axes[1].plot(coordinate, y_numerical, "r-", label="numérica")
    axes[1].set_title("Seção y=0.5")
    for axis in axes:
        axis.set_xlabel("coordenada variável")
        axis.set_ylabel("u")
        axis.grid(True, alpha=0.3)
        axis.legend()
    figure.suptitle(f"{method.upper()} | malha {grid} | k={wave_number}")
    figure.tight_layout()
    figure.savefig(
        output_directory / f"{method}_n{grid}_k{wave_number}_2D.png",
        dpi=180,
    )
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Gera gráficos 2D e 3D dos resultados do Trabalho 2."
    )
    parser.add_argument("--input", type=Path, default=Path("resultados"))
    parser.add_argument("--output", type=Path, default=Path("graficos"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    solution_files = sorted(args.input.glob("*_solucao.csv"))
    if not solution_files:
        raise FileNotFoundError(
            f"Nenhum *_solucao.csv foi encontrado em {args.input.resolve()}"
        )
    for solution_file in solution_files:
        method, grid, wave_number = parse_filename(solution_file)
        sections_file = solution_file.with_name(
            solution_file.name.replace("_solucao.csv", "_secoes.csv")
        )
        if not sections_file.exists():
            raise FileNotFoundError(f"Arquivo de seções ausente: {sections_file}")
        plot_surface(solution_file, args.output, method, grid, wave_number)
        plot_sections(sections_file, args.output, method, grid, wave_number)
    print(f"Gráficos gerados em: {args.output.resolve()}")


if __name__ == "__main__":
    main()
