<div align="center">

<img src="assets/icon_preview.png" alt="Shinkou MathDesk Logo" width="112" />

# Shinkou MathDesk

**纯 C99 零依赖桌面符号数学与科学计算工作台 · 完整 Risch 初等积分 · 所见即所得 2D 公式直写 · 精确/近似双视图**

[![License: MIT](https://img.shields.io/badge/License-MIT-0d9488.svg)](LICENSE)
[![Standard: C99](https://img.shields.io/badge/Standard-ISO%20C99-2563eb.svg)](#从源码构建)
[![Platform: Windows](https://img.shields.io/badge/Platform-Windows%20x64%20%7C%20CLI%20Cross--Platform-4f46e5.svg)](https://github.com/cuupe/Shinkou-MathDesk/releases)
[![Release](https://img.shields.io/github/v/release/cuupe/Shinkou-MathDesk?color=0d9488)](https://github.com/cuupe/Shinkou-MathDesk/releases)

[功能特性](#功能特性) · [界面预览](#界面预览) · [快速开始](#快速开始) · [命令行工具](#命令行工具-mathcli) · [从源码构建](#从源码构建) · [项目架构](#项目架构) · [开源协议](#开源协议)

</div>

---

## 简介

**Shinkou MathDesk** 是一款使用纯 **ISO C99** 编写的离线桌面计算机代数系统（CAS）与科学计算工作台。Windows 图形版（`ShinkouMathDesk.exe`）体积仅约 **2.1 MB**，**零外部运行库依赖**、免安装即点即用，并配套跨平台命令行引擎 `mathcli`。

软件核心涵盖完整的 **Risch 符号积分算法**、**精确优先（Exact-First）有理与代数求值引擎**、**所见即所得 2D 公式直写编辑器**、**Direct2D GPU 交互式函数绘图**、**原生 GDI+ 统计分布可视化** 以及 **完整分步数学推导与证明**。

---

## 功能特性

### 1. 完整 Risch 符号积分引擎
- **超越与代数混合微分塔**：实现 Hermite 约化、Rothstein-Trager 精确有限根和（`RootSum`）、Risch 微分方程（RDE）与参数 RDE、结构定理检验、Chebyshev 二项式与 Trager 超椭圆 Pell 求解。
- **严格非初等性证明**：对 $e^{-x^2}$、$\frac{\sin x}{x}$、$x^x$、$\frac{1}{\sqrt{x^3+1}}$ 等不可初等积分表达式，基于 Liouville / Risch / Chebyshev / Trager 定理给出分步证明，并可一键切换至特殊函数（`erf`、`Ei`、`Si`、`Ci`、`Li₂`、`Ti₂`、`Cl₂`、Fresnel `S`/`C`）或收敛级数展开。
- **自动求导回代核验**：支持精确通分求导恒等验证与分步恒等式核验。

### 2. 全引擎精确优先 + 「精确 | 近似」一键切换
- **精确代数与有理求值**：精确分数四则运算、二次根式化简与分母有理化（如 $\sin(\frac{\pi}{6}) + \sqrt{2} + 3^2 = \frac{19}{2} + \sqrt{2}$、$\frac{1}{1+\sqrt{2}} = \sqrt{2} - 1$）、特殊角三角/反三角、精确复数运算与离散组合概率分数（如 $\operatorname{binom}(10,3,\frac{1}{2}) = \frac{15}{128}$）。
- **精确有理矩阵与定积分**：16×16 内矩阵默认采用精确有理 Gauss-Jordan 消元（2D 真分式渲染逆矩阵、行列式、RREF 与方程组解），超规模自动切换至 AVX2 加速浮点引擎；定积分优先经牛顿-莱布尼茨闭式推导并与独立数值求积核验。
- **无理数默认小数，精确/近似随时切换**：可求精确闭式时默认给出精确值，一般无理数默认显示高精度小数；当结果同时存在精确与小数形式时，标题栏自动提供 **`精确 | 近似`** 分段切换按钮。

### 3. 六大数学领域 · 29 项计算引擎

| 领域 | 包含功能 |
| :--- | :--- |
| **计算** | 科学计算（精确求值与等式核验）、复数运算（精确高斯有理与极坐标）、万位高精度大数（内嵌 `mpdecimal`） |
| **微积分** | Risch 不定积分、含特殊函数/级数积分、含参批量积分、一/二/三重及含参/复线段定积分、高阶/混合/隐函数/数值/复泰勒求导、梯度/海森/拉普拉斯/散度/旋度/雅可比 |
| **极限级数** | 函数单双侧与无穷极限（洛必达法则与渐近常数识别）、通项与一/二阶递推数列分析、无穷级数敛散性判定/加速求和与泰勒/麦克劳林展开 |
| **图像与方程** | 多曲线 Direct2D GPU 交互式函数绘图（缩放、平移、自适应 Y 轴、复制高清图）、区间实根搜索与复/实牛顿求根 |
| **矩阵多项式** | 2D 可视化矩阵编辑器（10 项矩阵运算 + 分步 Gauss-Jordan 推导）、一元多项式运算与精确有理/根式/全复根求解 |
| **统计概率** | 描述统计 KPI 仪表盘 + 原生 GDI+ 频率直方图/正态拟合曲线/五数箱线图；概率分布 6 组快捷选择器 + `[0, 1]` 发生概率可视化进度条 |

### 4. 现代交互与可读性体验
- **所见即所得 2D 公式直写**：直接在自然数学排版上输入分式（`/`）、上标（`^`）、根号（`sqrt(`）、绝对值（`|`），定积分上下限、求导阶数、极限趋近点与求和起始项均内联可编辑；支持粘贴/导出 **LaTeX** 与 64 级撤销/重做。
- **双区全功能数学键盘**：左侧 5×5 专业函数区（基础 / 三角 / 特殊 / 概率）+ 右侧常驻 4×5 数字与运算区 + 方向穿梭键。
- **浅色 / 暗夜双主题 & 高 DPI 适配**：全矢量 GDI+/Direct2D 渲染，完美适配 100%–200% Windows 缩放，`Ctrl+D` 一键切换浅色/暗夜主题，`F6` 一键切换分步推导视图。

---

## 界面预览

<table>
  <tr>
    <td width="50%" align="center">
      <img src="docs/screenshots/eval-exact.png" alt="精确根式计算与函数图像" />
      <br /><sub><b>科学计算</b> · 二次根式精确化简与「精确 | 近似」切换</sub>
    </td>
    <td width="50%" align="center">
      <img src="docs/screenshots/matrix-exact.png" alt="精确有理矩阵逆矩阵" />
      <br /><sub><b>矩阵运算</b> · 2D 可视化矩阵输入与精确分数逆矩阵</sub>
    </td>
  </tr>
  <tr>
    <td width="50%" align="center">
      <img src="docs/screenshots/stats-light.png" alt="描述统计浅色仪表盘与直方图箱线图" />
      <br /><sub><b>描述统计（浅色）</b> · KPI 仪表盘 + 频率直方图、正态拟合与箱线图</sub>
    </td>
    <td width="50%" align="center">
      <img src="docs/screenshots/stats-dark.png" alt="描述统计暗夜模式与精确分数样本" />
      <br /><sub><b>描述统计（暗夜）</b> · 精确分数样本分析与简化根式标准差</sub>
    </td>
  </tr>
  <tr>
    <td width="50%" align="center">
      <img src="docs/screenshots/prob-normal.png" alt="概率分布正态分布与进度条" />
      <br /><sub><b>概率分布（连续）</b> · 6 分布快捷栏、发生概率进度条与分布曲线</sub>
    </td>
    <td width="50%" align="center">
      <img src="docs/screenshots/prob-binom.png" alt="概率分布二项分布精确分数" />
      <br /><sub><b>概率分布（离散精确）</b> · <code>binom(10,3,1/2) = 15/128</code> 精确分数与进度条</sub>
    </td>
  </tr>
</table>

---

## 快速开始

### 直接使用预编译发布版（推荐）
1. 前往 [Releases 页面](https://github.com/cuupe/Shinkou-MathDesk/releases) 下载最新便携压缩包 `ShinkouMathDesk-v3.0.0-win64-portable.zip`（或单独下载 `ShinkouMathDesk.exe`）。
2. 解压后直接双击 **`ShinkouMathDesk.exe`** 即可运行，无需安装，零外部依赖，完全本地离线计算。
3. 可运行目录中的 `check.bat` 或 `mathcli.exe --self-test` 快速校验核心计算引擎与性能基准。

### 常用快捷键

| 快捷键 | 功能 |
| :--- | :--- |
| `Enter` / `F5` | 立即执行计算（多行矩阵/样本框内用 `Ctrl+Enter`） |
| `F6` | 在「计算结果」与「推导与证明步骤」视图间切换 |
| `Ctrl+D` | 一键切换浅色 / 暗夜主题 |
| `Ctrl+L` | 聚焦并全选当前 2D 公式 |
| `Ctrl+Z` / `Ctrl+Y` | 64 级撤销 / 重做 |
| `Ctrl+滚轮` | 缩放结果公式与推导步骤视图 |
| `/` · `^` · `\|` · `Tab` | 直写 2D 分式 · 上标 · 绝对值 · 槽位跳转/函数自动补全 |

---

## 命令行工具 (`mathcli`)

`mathcli` 提供无头命令行计算接口，支持批处理、脚本调用与自动化验证：

```bash
# 运行全部 51 项内置自检
mathcli --self-test

# Risch 符号不定积分与非初等证明
mathcli risch "exp(x)/(1+exp(2*x))"
mathcli risch "1/sqrt(x^3+1)"

# 极限、无穷级数与泰勒展开
mathcli limit "(1-cos(x))/x^2" 0
mathcli series "1/n^2" 1

# 精确有理矩阵求逆与统计/概率
mathcli matrix inv "4 1 2; 1 3 0; 2 0 5"
mathcli prob "binom(10,3,1/2)" 0
mathcli stats "1/2, 2/3, 3/4, 5/6, 1"
```

---

## 从源码构建

### Windows（MinGW-w64 GCC）
需要安装支持 C99 的 MinGW-w64（`gcc` 与 `windres` 在 `PATH` 中）：

```bat
build-win.bat
```

脚本将编译并自动运行自检，生成：
- `ShinkouMathDesk.exe` — Windows 原生 GUI 桌面程序（静态链接，单文件独立运行）
- `mathcli.exe` — 命令行计算工具
- `bench.exe` — 数值与矩阵性能基准程序

### Linux / macOS / MSYS2（构建 CLI 与全部单元测试）

```bash
# 构建命令行版本 out/mathcli
make

# 编译并运行全部 41 组 C 单元测试 + 51 项 CLI 自检
make test

# 运行性能基准测试
make benchmark
```

---

## 项目架构

```text
Shinkou-MathDesk/
├── src/
│   ├── win.c / ui_draw.c / graph.c / gpu.c   # Win32 双栏工作台、矢量绘制与 Direct2D 绘图
│   ├── mathedit.c / mathview.c / mathfmt.c   # 2D 所见即所得公式编辑器、排版引擎与 LaTeX 互转
│   ├── matedit.c / statchart.c               # 可视化矩阵编辑器、原生 GDI+ 直方图/箱线图控件
│   ├── risch*.c / rde.c / rtower.c / dfield.c# 完整超越与代数 Risch 符号积分与微分塔
│   ├── exactval.c / exact.c / bigint.c       # 精确有理/二次根式/三角/复数求值与大整数运算
│   ├── analysis.c / prob.c / poly.c / matrix.c# 极限数列级数、概率统计、多项式、有理/AVX2 矩阵
│   ├── work.c / proof.c / cli.c              # 统一调度管线、符号回代核验与 CLI 入口
│   └── hp.c / h*.c / big.c                   # 任意精度十进制与复泰勒高阶导数引擎
├── vendor/mpdec/                             # 内嵌 mpdecimal（BSD-2-Clause，零外部 DLL）
├── tests/                                    # 41 组 C 单元测试与性能基准（test_*.c）
├── assets/                                   # 应用图标 (.ico / .png) 与高 DPI 清单
├── docs/screenshots/                         # 高 DPI 实机展示截图
├── tools/                                    # 图标生成与符号积分校验辅助脚本
├── build-win.bat / Makefile / check.bat      # Windows 与跨平台构建/校验脚本
└── LICENSE                                   # MIT 开源协议
```

---

## 第三方致谢

- 本项目在 [`vendor/mpdec/`](vendor/mpdec/COPYRIGHT.txt) 中内嵌了 Stefan Krah 开发的 [**mpdecimal**](https://www.bytereef.org/mpdecimal/)（BSD-2-Clause 协议），用于实现零外部依赖的高精度十进制大数与高精度微积分运算。

---

## 开源协议

本项目基于 [**MIT License**](LICENSE) 开源，可自由使用、修改与分发。
