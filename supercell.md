# supercell.py 使用说明

`supercell.py` 是一个用于生成超胞（supercell）的 Python 脚本，支持参数化和 YAML 配置文件输入，基于 ASE（Atomic Simulation Environment）实现。它可对原胞进行指定倍数和类型的扩展，并灵活控制元素顺序，便于后续材料模拟分析。

## 依赖

- Python 3.x
- [ASE](https://wiki.fysik.dtu.dk/ase/)
- numpy
- pyyaml

可通过如下命令安装依赖：

```bash
pip install ase numpy pyyaml
```

## 脚本参数

```bash
python scripts/supercell.py [-p PRIMITIVE] [-s SUPERCELL] [-m MULTIPLE] [-o ORDER [ORDER ...]] [-e EXPAND_TYPE] [-r]
```

参数说明：

- `-p`, `--primitive`  
  原胞结构文件路径，支持 VASP 格式（默认：`primitive_cell.vasp`）

- `-s`, `--supercell`  
  超胞结构输出路径（默认：`supercell.vasp`）

- `-m`, `--multiple`  
  超胞扩展倍数（正整数，默认：1）

- `-o`, `--order`  
  指定超胞结构中元素的排序（如 `-o O Fe` 让 O 排在 Fe 前；默认按原胞中元素顺序）

- `-e`, `--expand_type`  
  扩展方式，可选：`sc`（简单立方，默认）或 `fcc`（面心立方）

- `-r`, `--read`  
  从 `supercell.yaml` 读取参数并生成超胞，适合复现上一次的结构

## 基本用法

### 1. 直接生成超胞

```bash
python scripts/supercell.py -p primitive_cell.vasp -s supercell.vasp -m 8 -e sc
```

将 `primitive_cell.vasp` 扩展为 8 倍的简单立方超胞，输出到 `supercell.vasp`。

### 2. 指定元素顺序

```bash
python scripts/supercell.py -p primitive_cell.vasp -s supercell.vasp -m 4 -o O Fe
```

生成超胞时，将 O 元素排在 Fe 前。

### 3. 指定扩展类型为 fcc

```bash
python scripts/supercell.py -m 4 -e fcc
```

以面心立方方式扩展超胞。

### 4. 使用 YAML 配置复现超胞

首次生成超胞时会自动保存参数到 `supercell.yaml`。可通过 `-r` 选项复现同样的超胞：

```bash
python scripts/supercell.py -r
```

此时所有参数将从 `supercell.yaml` 读取。

## 生成的 YAML 文件

每次生成超胞后，会在当前目录下生成 `supercell.yaml`，记录了原胞、扩展倍数、元素顺序、扩展方式和超胞矩阵等参数。方便结构复现和追溯。

## 注意事项

- 输入结构推荐使用 VASP POSCAR/CONTCAR 格式。
- 元素顺序未指定时，自动采用原胞中的化学顺序。
- `expand_type` 目前仅支持 `sc` 和 `fcc`。
- 运行脚本前请确保目录下有原胞结构文件。

## 联系方式

如有问题，请在 [luomochen/Code](https://github.com/luomochen/Code) 提 issue 讨论。
