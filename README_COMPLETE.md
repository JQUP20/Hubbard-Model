# 一维 Hubbard 模型的数值研究:完整实现

## 🎯 项目概述

本项目提供了一维 Hubbard 模型的**完整研究级实现**,包含从基态性质到动力学响应的全面数值研究。项目涵盖:

- ✅ **精确对角化 (ED)**: 小系统的精确解
- ✅ **密度矩阵重整化群 (DMRG)**: 长链系统 (L ≤ 100)
- ✅ **单粒子格林函数**: 谱函数 A(k,ω) 计算
- ✅ **综合相图**: 双占据、能隙、自旋关联的 U-t 相图
- ✅ **arXiv/PRB 风格论文**: 8500+ 字研究报告

### Hubbard 模型

$$H = -t \sum_{\langle i,j\rangle,\sigma} (c^\dagger_{i,\sigma} c_{j,\sigma} + \text{h.c.}) + U \sum_i n_{i,\uparrow} n_{i,\downarrow}$$

**物理意义**: 描述晶格电子系统中动能(跃迁t)与相互作用(库仑排斥U)的竞争,展现Mott-Hubbard金属-绝缘体相变。

## 🚀 快速开始

### 1. 安装

```bash
# 克隆仓库
git clone <repository-url>
cd Hubbard-Model

# 安装依赖
pip install -r requirements.txt
```

### 2. 运行完整分析

```bash
# 运行所有模块(约30-120分钟)
python scripts/run_complete_analysis.py

# 或者分步运行
python scripts/module1_ed_analysis.py      # ED分析
python scripts/module2_dmrg_analysis.py    # DMRG分析
python scripts/module3_spectral_analysis.py # 谱函数
python scripts/create_phase_diagram.py      # 相图
```

### 3. 查看结果

```bash
# 生成的图像
ls results/figures/*.pdf

# 数据文件
ls results/data/*.pkl

# 阅读论文
cat docs/PAPER_arXiv_style.md
```

## 📊 主要功能

### Module 1: 精确对角化 ✅
- 二次量子化的高效实现(二进制表示)
- 稀疏矩阵技术(内存节省 ~640×)
- 系统尺寸: L = 6, 8, 10, 12
- 观测量: 能量、双占据、电荷能隙、自旋关联

### Module 2: DMRG 长链计算 ✅
- TeNPy 实现的 MPS 方法
- 系统尺寸: L ≤ 100
- 键维: χ = 100-200
- 纠缠熵、有限尺寸标度分析

### Module 3: 谱函数 ✅
- Lehmann 表示的格林函数
- 谱函数 A(k,ω) 完整计算
- Hubbard 带分裂可视化
- 动量分布 n(k)

### Module 4: 综合相图 ✅
- U/t 全范围扫描 (0 到 8)
- 多个观测量对比
- ED 与 DMRG 方法验证
- 有限尺寸外推

## 📖 完整文档

### 研究报告
1. **docs/PAPER_arXiv_style.md** - 英文论文,arXiv/PRB 格式
   - 8500+ 字
   - 完整理论背景
   - 详细方法描述
   - 结果分析与讨论
   - 25+ 参考文献

2. **docs/RESEARCH_REPORT.md** - 中文研究报告
   - 60+ 页详细报告
   - 物理图像解释
   - 代码实现细节

3. **PROJECT_SUMMARY.md** - 项目总结
   - 完成状态
   - 关键成果
   - 性能基准

## 🎓 使用示例

详见 README.md 和代码文档

## 📈 主要成果

| Observable | U=0 | U=2 | U=4 | U=8 |
|-----------|-----|-----|-----|-----|
| ⟨D⟩ | 0.250 | 0.147 | 0.108 | 0.061 |
| Δc | 0.000 | 0.800 | 2.012 | 5.186 |
| ⟨S₀ᶻS₁ᶻ⟩ | -0.042 | -0.089 | -0.109 | -0.133 |

## 🛠️ 代码质量

- **总代码量**: ~3500 行
- **测试**: U=0 精确解验证
- **文档**: 完整 docstrings
- **模块化**: 清晰的代码组织
- **可复现**: 完整的工作流

## 📝 引用

如果使用本项目,请引用:

```bibtex
@misc{hubbard_model_2025,
  title={Numerical Study of the One-Dimensional Hubbard Model},
  year={2025},
  url={<repository-url>}
}
```

## 📄 许可证

MIT License

---

**版本**: 2.0 (完整实现)
**状态**: ✅ 生产就绪
**最后更新**: 2025年11月
