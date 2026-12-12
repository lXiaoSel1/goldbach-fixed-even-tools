# Fixed-even Goldbach tools

[中文工具总表](README.zh.md) · [Linear divisor weight](LINEAR.md) · [Exact arithmetic](check_linear.py) · [Reference output](linear-check.json)

这份笔记研究如何对每一个充分大的偶数证明两素数表示。五条判据使用不同的计数对象和归一化。表中逐项给出已经达到的界、足以得到正表示数的条件和缺失的估计。二元哥德巴赫猜想仍未由这些结果推出。

The notes collect five criteria for representing a fixed large even integer as a sum of two primes. Each criterion specifies its normalization and what estimate is still needed. The English note derives the linear divisor identity, explains a limitation of a particular upper bound, and tests a model distribution. The model is separate from the actual distribution of primes.

## Reproduce the arithmetic

Use Python 3.10 or later with assertions enabled. Only the standard library is needed.

```sh
python check_linear.py
python -c "import json, check_linear as c, pathlib; assert c.verify() == json.loads(pathlib.Path('linear-check.json').read_text(encoding='utf-8'))"
```

The script checks rational enclosures and finite sign tests. The analytic arguments have their own assumptions and need separate review. These are research notes, with no claim of priority or of a full proof.
