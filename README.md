# crack128-01

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/gaozhiwei1998/crack128-01/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/gaozhiwei1998/crack128-01/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

## 做法

`main.py`（Python 3.13，纯标准库）读 `/input` 中唯一文件，写 `/output/<id>.out`，每行一个数的素因子（非降序、带重数、单空格分隔）。

三级流水线，便宜的先行：1000 以下素数试除剥小因子（余数小于 10^6 时试除本身即证明素性）；确定性 Miller-Rabin 判余数（4.76e9 以下用已证明的 2/7/61，以上用对 2^64 以下全部成立的七个基，强伪素数和 Carmichael 数都不会误判）；真合数用 Brent 版 Pollard rho 分解，gcd 每 128 步批量求一次，完全平方先用 `math.isqrt` 精确拆开，`x^2+c` 塌陷时换下一个 c 重启。重复的 X 走缓存，结果确定性生成、两次运行字节一致。

## 本地验证

- 公开样例端到端：360 → `2 2 2 3 3 5`，999999937 → 自身，1000000007×1000000009 正确拆分。
- 边界集：2、3、4、2^62−1、2^62−2、2^62−57（最大素数）、2^61、3^39、999999937²、2047、3215031751、561、1001、4294967297 全部正确。
- 暴力对拍：2..4999 与朴素试除逐一一致；60 个由已知大素数构造的数因子多重集一致。
- 耗时：128 个苛刻混合数（含 16 个双大素数半素数，比隐藏测试更密）本地约 0.19 s，远低于 0.75 s 上限。
