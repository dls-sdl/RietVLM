# 合成双相示例

`input.xy` 是金刚石与 PbSO₄ 的合成粉末谱。用 `instrument.instprm` 和两份 CIF 运行日常定量。`truth.txt` 记录模拟使用的质量比例。

- `phase1.cif` 为金刚石结构，CIF 标注 AMCSD 0011242，引用 R. W. G. Wyckoff, *Crystal Structures*, 2nd ed. (1963), vol. 1。[AMCSD](https://www.rruff.net/amcsd/)
- `phase2.cif` 为 PbSO₄ 结构，采用 GSAS-II 组合精修教程所用的初始结构参数。[GSAS-II 教程](https://advancedphotonsource.github.io/GSAS-II-tutorials/CWCombined/Combined%20refinement.htm)
