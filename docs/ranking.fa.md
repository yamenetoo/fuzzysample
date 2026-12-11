# رتبه‌بندی اعداد فازی

اعداد فازی ترتیب کلی ندارند، پس رتبه‌بندی آن‌ها به یک روش نیاز دارد. بیشتر روش‌ها هر عدد را به یک **شاخص رتبه‌بندی** حقیقی می‌نگارند؛ یکی از آن‌ها، درجهٔ امکان، جفت‌ها را مقایسه می‌کند.

```python
fz.ranking_index(sample, method="yager")      # index of every number
fz.rank(sample, method, descending=False)       # ranks 1..n (ties get the average rank)
fz.argsort(sample, method) / fz.sort(sample, method)
fz.compare(a, b, method)                        # +1, 0 or -1 element-wise
fz.possibility(a, b)                            # Pos(A >= B), element-wise
fz.preference_matrix(sample)                    # P[i, j] = Pos(A_i >= A_j)
```

## روش‌ها

| `method` | شاخص | منبع |
|---|---|---|
| `"yager"` | $\int_0^1 \frac{A^L_\alpha + A^U_\alpha}{2}\,d\alpha$؛ برابر با فاصلهٔ علامت‌دار از 0 و مقدار مورد انتظار Dubois–Prade | [[Yager1981](references.md#yager1981)], [[YaoWu2000](references.md#yaowu2000)] |
| `"signed_distance"` | نام دیگر `"yager"` | [[YaoWu2000](references.md#yaowu2000)] |
| `"centroid"` | مختصّ $x$ مرکز ثقل، $\int x\,\mu_A(x)\,dx \big/ \int \mu_A(x)\,dx$ | |
| `"cheng"` | فاصلهٔ مرکز ثقل $(x_0, y_0)$ از مبدأ، $\sqrt{x_0^2 + y_0^2}$ | [[Cheng1998](references.md#cheng1998)] |
| `"liou_wang"` | $\lambda\int_0^1 A^U_\alpha\,d\alpha + (1-\lambda)\int_0^1 A^L_\alpha\,d\alpha$، با شاخص خوش‌بینی $\lambda$ = `lam` | [[LiouWang1992](references.md#liouwang1992)] |
| `"abbasbandy_asady"` | فاصلهٔ علامت $\operatorname{sign}\!\big(\int (A^L_\alpha + A^U_\alpha)\big)\big(\int \lvert A^L_\alpha\rvert^p + \lvert A^U_\alpha\rvert^p\big)^{1/p}$، $p$ = `p` (پیش‌فرض 2) | [[AbbasbandyAsady2006](references.md#abbasbandyasady2006)] |
| `"chen"` | مجموعه‌های بیشینه‌ساز و کمینه‌ساز با نمای `k`؛ به کل نمونه وابسته است | [[Chen1985](references.md#chen1985)] |
| `"value"` | مقدار Delgado–Vila–Voxman، $\int_0^1 2\alpha\,\frac{A^L_\alpha + A^U_\alpha}{2}\,d\alpha$ | [[DelgadoVilaVoxman1998](references.md#delgadovilavoxman1998)] |

یک تابع فراخوانی‌پذیر `f(sample) -> array` را نیز می‌توان به‌عنوان `method` داد.

## مثال

سه عدد مثلثی $A_1 = (1, 2, 3)$، $A_2 = (2, 3, 5)$ و $A_3 = (0, 4, 5)$: اعداد $A_2$ و $A_3$ شاخص Yager یکسان ولی شکل متفاوت دارند، پس روش‌ها در ترتیب آن‌ها اختلاف دارند.

```python
A = fz.triangular([1, 2, 0], [2, 3, 4], [3, 5, 5])
for m in ["yager", "centroid", "cheng", "abbasbandy_asady", "chen", "value"]:
    print(m, fz.ranking_index(A, m).round(4), fz.rank(A, m))
```

```text
yager             [2.     3.25   3.25  ]  [1.  2.5 2.5]
centroid          [2.     3.3333 3.    ]  [1.  3.  2. ]
cheng             [2.0276 3.35   3.0185]  [1.  3.  2. ]
abbasbandy_asady  [2.9439 4.761  5.0662]  [1.  2.  3. ]
chen              [0.4168 0.607  0.639 ]  [1.  2.  3. ]
value             [2.     3.1667 3.5   ]  [1.  2.  3. ]
```

## درجهٔ امکان

$$
\mathrm{Pos}(A \ge B) = \sup\{\alpha : A^U_\alpha \ge B^L_\alpha\}
$$

درجهٔ امکان [[DuboisPrade1983](references.md#duboisprade1983)] ارتفاعی است که در آن سمت راست $A$ به سمت چپ $B$ می‌رسد. وقتی $A$ در سمت چپ $B$ نباشد برابر 1 است، و ضرورت برتری اکید برابر $1 - \mathrm{Pos}(B \ge A)$ است.

```python
fz.preference_matrix(A).round(3)
# [[1.    0.5   0.6  ]
#  [1.    1.    0.833]
#  [1.    1.    1.   ]]
```
