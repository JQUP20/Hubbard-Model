# 一维 Hubbard 模型的数值研究：从基态相图到动力学分离

## 项目概述

本项目对一维 Hubbard 模型进行全面的数值研究，探索电子动能 (t) 与在位库仑排斥 (U) 之间的竞争如何决定系统的基态性质、激发特性和动力学行为。

### Hubbard 模型哈密顿量

```
H = -t ∑_{⟨i,j⟩,σ} (c†_{i,σ} c_{j,σ} + h.c.) + U ∑_i n_{i,↑} n_{i,↓}
```

## 研究内容

1. **静态性质**: 基态能量、Mott-Hubbard 相变、磁学关联、纠缠特性
2. **激发性质**: 单粒子谱函数、能隙的打开
3. **动力学性质**: 实时演化、自旋-电荷分离现象的可视化

## 技术方法

- **精确对角化 (ED)**: 小尺寸系统的精确解
- **密度矩阵重整化群 (DMRG)**: 大尺寸系统的高精度计算

## 项目结构

```
Hubbard-Model/
├── src/
│   ├── ed/              # 精确对角化实现
│   │   ├── basis.py     # Fock空间基矢构建
│   │   ├── hamiltonian.py  # 哈密顿量构建
│   │   └── observables.py  # 物理量计算
│   ├── dmrg/            # DMRG计算
│   │   ├── ground_state.py  # 基态计算
│   │   └── dynamics.py      # 动力学演化
│   └── utils/           # 工具函数
│       ├── plotting.py  # 绘图工具
│       └── analysis.py  # 数据分析
├── notebooks/           # Jupyter notebooks
├── results/             # 计算结果
│   ├── data/           # 数据文件
│   └── figures/        # 图像
├── tests/              # 单元测试
└── docs/               # 文档和报告
```

## 安装依赖

```bash
pip install -r requirements.txt
```

## 使用方法

### 模块 1: 精确对角化

```python
from src.ed.hamiltonian import HubbardED

# 创建系统
ed = HubbardED(L=8, N_up=4, N_down=4, t=1.0, U=4.0)

# 求解基态
E0, psi0 = ed.solve_ground_state()

# 计算物理量
double_occupancy = ed.calculate_double_occupancy()
spin_correlation = ed.calculate_spin_correlation()
charge_gap = ed.calculate_charge_gap()
```

### 模块 2: DMRG 计算

```python
from src.dmrg.ground_state import run_dmrg

# DMRG计算
results = run_dmrg(L=64, N=64, U=4.0, chi_max=200)
```

### 模块 3: 动力学演化

```python
from src.dmrg.dynamics import SpinChargeSeparation

# 自旋-电荷分离模拟
scs = SpinChargeSeparation(L=64, N=63, U=4.0)
charge_density, spin_density = scs.time_evolution(t_max=10.0)
```

## 主要结果

1. **Mott-Hubbard 相变**: 电荷能隙随 U/t 的演化
2. **关联函数**: 自旋关联的幂律衰减
3. **谱函数**: 上下 Hubbard 带的分裂
4. **自旋-电荷分离**: holon 和 spinon 的不同传播速度

## 参考文献

1. P. Fazekas, *Lecture Notes on Electron Correlation and Magnetism*
2. U. Schollwöck, *The density-matrix renormalization group in the age of matrix product states*
3. F. H. L. Essler et al., *The One-Dimensional Hubbard Model*

## 作者

本项目为一维强关联电子系统的教学和研究目的而开发。

## 许可证

MIT License
