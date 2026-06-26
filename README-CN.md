# mini-nuclear-physics

**从零开始、零依赖的纯 C 语言实现** —— 涵盖核物理全领域：强子结构（QCD）、核结构与核反应、中子物理、重离子碰撞、核天体物理、核能工程、放射性衰变。

> ⚛️ 所有实现均为自包含的纯 C（C99/C11）代码，除标准库外无任何外部依赖。每个子模块均可通过各自的 `Makefile` 独立编译。

---

## 子模块

| 子模块 | 主题 | 核心课程 |
|-------|------|---------|
| [mini-hadron-structure](mini-hadron-structure/) | 夸克模型、MIT 袋模型、手征对称性（PCAC、手征微扰论）、QCD 势、强子形状因子、深度非弹性散射（DIS） | MIT 8.701/8.811, Stanford PHYSICS 262 |
| [mini-heavy-ion](mini-heavy-ion/) | 核间势（邻近势、折叠势、Bass 势）、熔合/碎裂截面、参与者-旁观者模型、超重元素 | MIT 22.101, Stanford PHYSICS 363 |
| [mini-neutron-physics](mini-neutron-physics/) | 中子截面（ENDF/B-VIII 核数据库）、扩散与输运理论（P_N, S_N）、临界（k_eff）、慢化、点堆动力学 | MIT 22.05/22.106, Stanford ME 464 |
| [mini-nuclear-astrophysics](mini-nuclear-astrophysics/) | 热核反应率、S 因子、Gamow 峰、核合成链（pp、CNO、r/s-过程）、太阳中微子、核质量模型 | MIT 22.101, Stanford PHYSICS 362 |
| [mini-nuclear-energy](mini-nuclear-energy/) | 裂变物理、中子扩散与临界、反应堆动力学（缓发中子）、燃料循环（Bateman 燃耗）、热工水力反馈 | MIT 22.05/22.06, Stanford ME 464 |
| [mini-nuclear-reactions](mini-nuclear-reactions/) | 截面理论（分波展开）、光学模型、Hauser-Feshbach、DWBA、耦合道、Breit-Wigner 与 R-矩阵共振理论 | MIT 22.101, Stanford PHYSICS 363 |
| [mini-nuclear-structure](mini-nuclear-structure/) | 液滴模型与 Bethe–Weizsäcker 公式、壳模型（自旋-轨道耦合、幻数）、集体模型（转动、振动、对关联）、核形状与形变 | MIT 22.101, Stanford PHYSICS 362 |
| [mini-radioactivity](mini-radioactivity/) | α/β/γ 衰变理论（Gamow, Fermi, Weisskopf）、Bateman 衰变链、放射性测年（¹⁴C, U-Pb, K-Ar）、核医学（PET, SPECT, 治疗） | MIT 22.01, Stanford PHYSICS 261 |

---

## 设计哲学

1. **零依赖** —— 每个子模块仅需 C99/C11 编译器和标准库即可编译，无需任何外部数值计算或物理库。
2. **从第一性原理出发** —— 每项实现均追溯原始物理文献（例如：Gamow 1928 α衰变理论、Chodos et al. 1974 MIT 袋模型、B²FH 1957 元素合成理论）。
3. **分层知识设计** —— 代码以 L1–L8 知识层级标注：L1 定义 → L4 基本定律 → L6 典型系统，支持从本科到研究生的渐进式学习。
4. **自包含且可修改** —— 每个子模块均包含 `Makefile`、`include/`、`src/`、`tests/` 和 `docs/`。复制任一文件夹至任意位置即可编译。

---

## 构建方式

每个子模块均可独立构建。以第一个子模块为例：

```bash
cd mini-hadron-structure
make all        # 编译库 + 测试 + 示例
make test       # 运行测试套件
```

需要 **GCC** 和 **GNU Make**。

---

## 项目结构

```
mini-nuclear-physics/
├── .gitignore                    # 构建产物、IDE 文件、操作系统文件
├── README.md                     # 本文件（英文版）
├── README-CN.md                  # 中文版
├── mini-hadron-structure/        # QCD 强子物理：夸克模型、袋模型、手征对称性
├── mini-heavy-ion/               # 重离子碰撞物理与超重元素
├── mini-neutron-physics/         # 中子输运、扩散、临界、动力学
├── mini-nuclear-astrophysics/    # 恒星核合成与热核反应率
├── mini-nuclear-energy/          # 反应堆物理：裂变、燃料循环、动力学
├── mini-nuclear-reactions/       # 核反应理论与模型
├── mini-nuclear-structure/       # 核结构：壳模型、集体模型、核形状
└── mini-radioactivity/           # 放射性衰变：α/β/γ、衰变链、测年、核医学

```

---

## 许可证

MIT © nano-everything
