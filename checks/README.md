# 計算の台本 / Scripts

反例の説明に出てくる数を、論文の定義から計算し直す台本です。1 本が論文 1 本に当たり、例が仮定を満たす事と主張が崩れる事も確かめます。

Each script recomputes the numbers of one explanation from the definitions of the paper. It also checks that the example satisfies the assumptions and that the claim fails.

```
python checks/PH1_001.py
```

最後の行に OK と出れば、確かめをすべて通っています。Python 3.12 で動かしました。標準ライブラリのほかに、物によって sympy・mpmath・numpy を使います。

The last line is OK if every check passes. We used Python 3.12; some scripts need sympy, mpmath or numpy.
