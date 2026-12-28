# 5. Filtreleme ve smoothing

Ölçüler epok epok gelir ve bu arada bilinmeyenlerin bir kısmı değişir: Alıcı hareket eder, saati ilerler, atmosfer değişir. Hiçbir şey değişmemiş gibi davranmadan, daha
önce ölçülen her şeyi nasıl kullanırız? Bütün veri elimize geçtiğinde de sonraki ölçüler önceki sonuçları nasıl iyileştirir? İlk soru *Kalman filtresine*
([Kalman, 1960][kalman-1960]), ikincisi *smoother*'a (geriye doğru yumuşatma) götürür. Bölüm, [4. bölümün](04-least-squares.md) 4.12 kısmının bittiği yerden devam ediyor ve
kovaryansların yayılmasını [ek A'dan](appendix-a-mathematics.md) alıyor.

## 5.1 Unutan bir ortalama

$k$ ölçünün ortalaması adım adım hesaplanabilir. $\hat x_k=\frac1k\sum y_i$ ve $\sum_{i<k}y_i=(k-1)\hat x_{k-1}$ ifadelerinden şu çıkar:

```math
\hat x_k=\frac{(k-1)\hat x_{k-1}+y_k}{k}=\hat x_{k-1}+\frac1k\,(y_k-\hat x_{k-1}). \tag{5.1}
```

Yeni değer = eski değer + kazanç çarpı (ölçü eksi beklenen değer). Son ortalama ve $k$ sayısı dışında hiçbir şey saklamak gerekmez. $1/k$ kazancı (gain) giderek küçülür. 1000
ölçüden sonra yeni bir ölçünün neredeyse hiç etkisi kalmaz. Büyüklük sabitse bu doğrudur. Yavaş yavaş değişiyorsa yanlıştır: Ortalama geride kalır ve sonunda yerinde sayar,
hesaplanan $\sigma/\sqrt k$ standart sapması ise giderek daha iyi bir sonuç vaat eder.

Çaresi basittir. İki ölçü arasında büyüklüğün değişmiş olabileceğini kabul eder ve *varyansını* biraz *büyütürüz*. Eski bilgi ağırlık yitirir, kazanç sıfıra gitmez ve kestirim
değişiklikleri izler. Kalman filtresinin bütün fikri budur. Geriye, bunu çok sayıda bilinmeyen için birden ve doğru kazançla yapmak kalır.

## 5.2 Model: durum, geçiş, süreç gürültüsü

$k$ epokundaki bilinmeyenler vektörüne **durum** (state) denir ve $\mathbf x_k$ ile gösterilir. Problemi iki denklem tanımlar
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm):

```math
\mathbf x_k=\boldsymbol\Phi_k\,\mathbf x_{k-1}+\mathbf w_k,\qquad \mathbf w_k\sim(\mathbf 0,\ \mathbf S_k) \tag{5.2}
```

```math
\mathbf y_k=\mathbf A_k\,\mathbf x_k+\mathbf e_k,\qquad\quad\ \mathbf e_k\sim(\mathbf 0,\ \mathbf R_k) \tag{5.3}
```

$(\mathbf 0,\mathbf S)$ gösterimi, ortalaması sıfır ve kovaryansı $\mathbf S$ olan rastgele bir vektör demektir. İkinci denklem 4. bölümdeki doğrusal modeldir. Birincisi
yenidir. **Geçiş matrisi** (transition matrix) $\boldsymbol\Phi_k$, beklenmedik bir şey olmazsa durumun nasıl devam edeceğini söyler; sabit bilinmeyenler için birim matristir.
**Süreç gürültüsü** (process noise) $\mathbf w_k$, değişimin öngörülemeyen kısmıdır. Değerini bilmeyiz, ama tipik olarak ne kadar büyük olduğunu söylemek zorundayız:
$\mathbf S_k$ budur. Bütün $\mathbf w_k$ ve $\mathbf e_k$ vektörlerinin birbirinden ve başlangıç durumundan bağımsız olduğunu varsayıyoruz.

Her epok için iki kestirimi birbirinden ayırıyoruz. Kovaryansı $\mathbf Q_k^-$ olan $\hat{\mathbf x}_k^-$ *öngörüdür* (prediction), yani $k$ epokunun ölçüleri kullanılmadan
önceki değerdir. Kovaryansı $\mathbf Q_k$ olan $\hat{\mathbf x}_k$ ise *filtrelenmiş* durumdur, yani ölçüler kullanıldıktan sonraki değerdir.

## 5.3 Öngörü

$\hat{\mathbf x}_{k-1}$ ve $\mathbf Q_{k-1}$ bilinsin. $\mathbf w_k$ için en iyi tahmin sıfırdır, öyleyse:

```math
\hat{\mathbf x}_k^-=\boldsymbol\Phi_k\,\hat{\mathbf x}_{k-1}. \tag{5.4}
```

Bu öngörünün hatası $\mathbf x_k-\hat{\mathbf x}_k^-=\boldsymbol\Phi_k(\mathbf x_{k-1}-\hat{\mathbf x}_{k-1})+\mathbf w_k$ olur. İki terim birbirinden bağımsızdır, çünkü
$\mathbf w_k$, $\hat{\mathbf x}_{k-1}$ kestirimine giren her şeye göre gelecekte kalır. Kovaryansları toplanır:

```math
\mathbf Q_k^-=\boldsymbol\Phi_k\mathbf Q_{k-1}\boldsymbol\Phi_k^\top+\mathbf S_k . \tag{5.5}
```

Bu adım hiçbir bilgi eklemez. Zaman geçer ve genelde belirsizlik büyür.

## 5.4 Güncelleme

Şimdi $\mathbf y_k$ ölçüleri geliyor. Bu kısımda $k$ indisini yazmıyoruz. $\mathbf x$ hakkında iki bilgi kaynağımız var: kovaryansı $\mathbf Q^-$ olan $\hat{\mathbf x}^-$ öngörüsü ve
kovaryansı $\mathbf R$ olan $\mathbf y$ ölçüleri.

**Birinci türetme: ağırlıklı ortalama.** Öngörü, durumun kendisinin ölçüsü gibi yazılabilir: kovaryansı $\mathbf Q^-$ olan $\hat{\mathbf x}^-=\mathbf x+\text{hata}$. (5.3) ile
birlikte bu bir en küçük kareler problemidir ve normal denklemleri şunlardır:

```math
\bigl((\mathbf Q^-)^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A\bigr)\,\hat{\mathbf x}=(\mathbf Q^-)^{-1}\hat{\mathbf x}^-+\mathbf A^\top\mathbf R^{-1}\mathbf y . \tag{5.6}
```

Bu, (4.4) ağırlıklı ortalamasının matris biçimidir: Ağırlıklar toplanır ve her kaynak ağırlığıyla orantılı katkı yapar. Bu denklemi 4.12 kısmında zaten dönüştürmüştük. Sonuç
şudur:

```math
\hat{\mathbf x}=\hat{\mathbf x}^-+\mathbf K(\mathbf y-\mathbf A\hat{\mathbf x}^-),\qquad \mathbf K=\mathbf Q^-\mathbf A^\top(\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R)^{-1} \tag{5.7}
```

```math
\mathbf Q=(\mathbf I-\mathbf K\mathbf A)\,\mathbf Q^- . \tag{5.8}
```

**İkinci türetme: en küçük varyans.** Diyelim ki yalnızca düzeltmenin ölçü ile öngörü arasındaki farka göre doğrusal olmasını istiyoruz, yani
$\hat{\mathbf x}=\hat{\mathbf x}^-+\mathbf K(\mathbf y-\mathbf A\hat{\mathbf x}^-)$, ve en iyi $\mathbf K$ matrisini arıyoruz. $\boldsymbol\delta^-=\mathbf x-\hat{\mathbf x}^-$ ile
güncellemeden sonraki hata şöyledir:

```math
\mathbf x-\hat{\mathbf x}=\boldsymbol\delta^--\mathbf K(\mathbf A\mathbf x+\mathbf e-\mathbf A\hat{\mathbf x}^-)=(\mathbf I-\mathbf K\mathbf A)\,\boldsymbol\delta^--\mathbf K\mathbf e .
```

İki terim birbirinden bağımsızdır. Bu yüzden *herhangi* bir $\mathbf K$ matrisi için şu geçerlidir:

```math
\mathbf Q=(\mathbf I-\mathbf K\mathbf A)\,\mathbf Q^-(\mathbf I-\mathbf K\mathbf A)^\top+\mathbf K\mathbf R\mathbf K^\top . \tag{5.9}
```

Buna *Joseph biçimi* (Joseph form) denir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm). Çarpımları açıyor ve
$\mathbf D=\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R$ ile $\mathbf K_0=\mathbf Q^-\mathbf A^\top\mathbf D^{-1}$ kısaltmalarını kullanıyoruz:

```math
\begin{aligned}
\mathbf Q&=\mathbf Q^--\mathbf K\mathbf A\mathbf Q^--\mathbf Q^-\mathbf A^\top\mathbf K^\top+\mathbf K\mathbf D\mathbf K^\top\\
&=\mathbf Q^--\mathbf K_0\mathbf D\mathbf K_0^\top+(\mathbf K-\mathbf K_0)\,\mathbf D\,(\mathbf K-\mathbf K_0)^\top .
\end{aligned} \tag{5.10}
```

İkinci satır, $\mathbf K_0\mathbf D=\mathbf Q^-\mathbf A^\top$ kullanılarak yeniden çarpılınca doğrulanır. Yalnızca son terim $\mathbf K$ matrisine bağlıdır. Köşegen elemanları
ağırlıklı karelerin toplamıdır ve hiçbir zaman negatif olmaz. Bu terim sıfır olduğunda, her bir bilinmeyenin varyansı ve dolayısıyla bütün varyansların toplamı ($\mathbf Q$
matrisinin izi) en küçüktür: $\mathbf K=\mathbf K_0$. (5.7) formülündeki kazanç budur. Bu kazançla
$\mathbf Q=\mathbf Q^--\mathbf K\mathbf D\mathbf K^\top=(\mathbf I-\mathbf K\mathbf A)\mathbf Q^-$ olur, bu da (5.8) formülüdür.

(5.10) eşitliği bir şey daha öğretir. Kazançtaki küçük bir hata varyansı yalnızca ikinci mertebeden büyütür. Filtre, *kestirim* söz konusu olduğunda, $\mathbf R$ ve $\mathbf S$
hakkındaki orta düzeyde yanlış varsayımları hoş görür. *Hesaplanan* kovaryans (5.8) ise ancak varsayımlar doğruysa doğrudur.

**Hangi biçimle hesaplamalı?** (5.8) eşitliği kısadır, ama çok belirsiz bir durum çok hassas bir ölçüyle karşılaştığında yuvarlama hataları $\mathbf Q$ matrisinin simetrisini
bozabilir, hatta negatif varyanslar üretebilir. Joseph biçimi, yapısı gereği pozitif olan iki matrisin toplamıdır. Daha güvenlidir, ama daha çok işlem ister. Yaygın bir orta yol,
(5.8) formülünün ardından $\mathbf Q\leftarrow\frac12(\mathbf Q+\mathbf Q^\top)$ uygulamaktır.

**Kazanç ne yapar.** Doğrudan ölçülen tek bir bilinmeyen için ($A=1$):

```math
K=\frac{Q^-}{Q^-+R},\qquad Q=\frac{Q^-R}{Q^-+R} . \tag{5.11}
```

Öngörü ölçüden çok daha kötüyse $K\approx1$ olur ve ölçü olduğu gibi alınır. Çok daha iyiyse $K\approx0$ olur ve ölçü neredeyse yok sayılır. Hiç ölçülmeyen durumlar da
$\mathbf Q^-$ matrisinin köşegen dışı elemanları yoluyla düzeltilir. GNSS'te bu sürekli olur: Hiçbir ölçü tek başına troposferi içermez, ama
yükseklikle olan korelasyonu sayesinde troposfer kestirimi de bilgi kazanır.

**Elle bir örnek.** Bir teknenin yüksekliği $\sigma=2$ m ile 10 m olarak öngörülüyor. $\sigma=1$ m ile 13 m ölçüyoruz. O zaman $K=4/(4+1)=0.8$, yeni yükseklik
$10+0.8\cdot3=12.4$ m ve varyans $4\cdot1/5=0.8$ m² olur; bu 0.89 m standart sapma demektir. Bir sonraki epoka kadar yükseklik yaklaşık 0.45 m değişebilir, yani 0.2 m² varyans
eklenir. Öngörü, 1.0 m² varyansla 12.4 m olur. 12 m'lik ikinci bir ölçü $K=0.5$ kazancını, 12.2 m yüksekliği ve 0.5 m² varyansı verir. Süreç gürültüsü olmasaydı
$K=0.8/1.8=0.44$, 12.22 m ve 0.44 m² çıkardı.

Python'da filtre iki kısa fonksiyondan oluşur. Bunları bölüm boyunca kullanıyoruz.

```python
import numpy as np


def predict(x, Q, Phi, S):
    return Phi @ x, Phi @ Q @ Phi.T + S


def update(x, Q, y, A, R):
    """Filtered state, its covariance, innovation and its covariance."""
    innovation = y - A @ x
    D = A @ Q @ A.T + R
    K = np.linalg.solve(D, A @ Q).T               # Q A' D^-1
    Q = Q - K @ D @ K.T
    return x + K @ innovation, 0.5 * (Q + Q.T), innovation, D


one = np.eye(1)
x, Q = np.array([10.0]), 4.0 * one
for y, S in ((13.0, 0.0), (12.0, 0.2)):
    x, Q = predict(x, Q, one, S * one)
    x, Q, _, _ = update(x, Q, np.array([y]), one, 1.0 * one)
    print(f"height {x[0]:.2f} m, variance {Q[0, 0]:.2f} m^2")
```

```text
height 12.40 m, variance 0.80 m^2
height 12.20 m, variance 0.50 m^2
```

## 5.5 Durumlar zaman içinde nasıl davranır

Filtrelemenin ustalığı, her durumun nasıl değiştiğini tanımlamaktır. GNSS'te dört tür yeter.

![Simüle edilmiş beyaz gürültü, random walk ve Gauss-Markov süreci](figures/ch05-processes.svg)

*Şekil 5.1. Üç sürecin simüle edilmiş örnekleri, her biri beşer kez üretildi. Beyaz gürültünün belleği yoktur. Random walk sınırsız biçimde uzaklaşır; standart sapması (kesikli
çizgi) zamanın kareköküyle büyür. Korelasyon süresi 300 s olan bir Gauss-Markov süreci kendi standart sapması içinde kalır ve birkaç korelasyon süresi sonra değerini
unutur.*

**Sabit.** $\Phi=1$, $S=0$. Duran bir istasyonun konumu, kesintisiz bir faz ölçüsünün ambiguity'si, bir donanım gecikmesi.

**Beyaz gürültü (white noise).** Yeni değerin eskisiyle hiçbir ilgisi yoktur. Sıradan bir alıcının saati böyle ele alınır, çünkü her an sıçrayabilir ve kayabilir. Bu durum 5.6
kısmının konusudur.

**Random walk.** Durum, birbirinden bağımsız rastgele adımlarla değişir. Her birinin varyansı $s$ olan $n$ adımdan sonra toplam değişimin varyansı $n s$ olur. Zamanla orantılı
büyür. Veri aralığından bağımsız olmak için gürültü saniye başına verilir:

```math
\Phi=1,\qquad S=q^2\,\Delta t . \tag{5.12}
```

$S$ birimi m² olan bir varyans olduğundan $q$ büyüklüğünün birimi $\mathrm m/\sqrt{\mathrm s}$ olur. $t$ süresi sonundaki değişimin standart sapması $q\sqrt t$ kadardır. Bu tanım
kendi içinde tutarlıdır: 15 s'lik iki adım $q^2\cdot15+q^2\cdot15=q^2\cdot30$ verir, 30 s'lik tek adım da aynısını. Filtrenin sonucu, iki ölçü arasındaki sürenin nasıl
bölündüğüne bağlı değildir. Bazı değerler:

| $q$ | örnek | 30 s sonra | 1 h sonra | 1 gün sonra |
|---|---|---|---|---|
| $10^{-4}\ \mathrm m/\sqrt{\mathrm s}$ | zenit ıslak gecikmesi ([Kouba, 2015][kouba-2015], 4.2 kısmı) | 0.5 mm | 6 mm | 29 mm |
| $10^{-5}\ \mathrm m/\sqrt{\mathrm s}$ | troposfer gradyanı | 0.05 mm | 0.6 mm | 2.9 mm |
| $10^{-3}\ \mathrm m/\sqrt{\mathrm s}$ | iki uydu sistemi arasındaki bias | 5.5 mm | 6 cm | 29 cm |
| $2\times10^{-2}\ \mathrm m/\sqrt{\mathrm s}$ | bir uydunun iyonosfer gecikmesi | 11 cm | 1.2 m | |

(Bu büyüklüklerin kendisi [9. bölümün](09-troposphere.md), [10. bölümün](10-ionosphere.md) ve [13. bölümün](13-single-point-positioning.md) konusudur. *Zenit ıslak gecikmesi*,
düşey gelen bir sinyalin su buharı yüzünden gecikmesidir; *gradyan* ise havanın yol açtığı gecikmenin gökyüzünün bir yanından öteki yanına nasıl değiştiğini tanımlar.)

**Birinci dereceden Gauss-Markov süreci.** Random walk sınırsız biçimde uzaklaşır. Birçok büyüklük ise böyle değildir: İki alıcı arasındaki iyonosfer gecikmesi farkı, sıfır çevresinde tipik
bir büyüklükte değişir. Varyansı $\sigma^2$ olarak sabit kalan ve değerini yavaş yavaş unutan bir süreç istiyoruz. Şu ifadeden yola çıkıyoruz:

```math
x_k=\varphi\,x_{k-1}+w_k,\qquad 0<\varphi<1 . \tag{5.13}
```

(Bu bölümde $\varphi$ enlem değil, bu çarpandır.)

*Varyans.* İki terim bağımsızdır, öyleyse $\mathrm{Var}(x_k)=\varphi^2 \mathrm{Var}(x_{k-1})+S$. Varyans $\sigma^2$ olarak kalacaksa $\sigma^2=\varphi^2\sigma^2+S$ olmalıdır,
buradan:

```math
S=(1-\varphi^2)\,\sigma^2 . \tag{5.14}
```

*Otokorelasyon.* (5.13) eşitliğini $x_{k-1}$ ile çarpıyor ve beklenen değerini alıyoruz. $w_k$ ile $x_{k-1}$ bağımsızdır, bu yüzden $E(x_kx_{k-1})=\varphi\sigma^2$ olur. Bunu $n$ kez
yineleyince $E(x_{k+n}x_k)=\varphi^n\sigma^2$ çıkar. İki epok arasındaki korelasyon, aralarındaki uzaklıkla geometrik olarak azalır.

*Aralığa bağlılık.* $\varphi$ değeri belirli bir $\Delta t$ için geçerlidir. Random walk'ta olduğu gibi, iki adım, uzun tek bir adımla aynı sonucu vermelidir:
$\varphi(\Delta t_1+\Delta t_2)=\varphi(\Delta t_1) \varphi(\Delta t_2)$. Bu özelliği taşıyan, $\varphi(0)=1$ değerinden başlayıp azalan sürekli fonksiyonlar üstel
fonksiyonlardır:

```math
\varphi=e^{-\Delta t/\tau},\qquad E\bigl(x(t+\Delta t)\,x(t)\bigr)=\sigma^2e^{-\Delta t/\tau} . \tag{5.15}
```

$\tau$ sabitine **korelasyon süresi** (correlation time) denir. $\tau$ kadar sonra korelasyon $e^{-1}=37$ % değerine, $3\tau$ kadar sonra %5'e iner. (5.14) gürültüsü de koşulu
sağlar: İki adım $\varphi_2^2(1-\varphi_1^2)\sigma^2+(1-\varphi_2^2)\sigma^2=(1-\varphi_1^2\varphi_2^2)\sigma^2$ verir.

*Geçiş evresi (transient).* Süreç başka bir $V_0$ varyansıyla başlarsa, varyans formülünü art arda uygulamak $V(t)=\sigma^2+(V_0-\sigma^2)e^{-2t/\tau}$ verir. Uzun bir kesintiden
sonra filtre, büyüklüğün genel boyutu olan $\sigma$ dışında hiçbir şey bilmez. Random walk'un varyansı ise sınırsız büyümeyi sürdürürdü.

*Sınır durumlar.* $\Delta t\ll\tau$ için $\varphi\approx1-\Delta t/\tau$ ve $S\approx2\sigma^2\Delta t/\tau$ olur. O zaman süreç neredeyse bir random walk'tur ve:

```math
q=\sigma\sqrt{2/\tau} . \tag{5.16}
```

$\Delta t\gg\tau$ için $\varphi\approx0$ ve $S\approx\sigma^2$ olur: beyaz gürültü. Gauss-Markov süreci bu ikisini birbirine bağlar. Örnek: $\sigma=6$ cm (mesafenin her km'si için
3 mm ve 20 km) ve $\tau=300$ s ile (5.16) formülü $q=4.9\ \mathrm{mm}/\sqrt{\mathrm s}$ verir.

*Bilinen bir eğrinin çevresinde.* Bir $m(t)$ modeli, örneğin bir iyonosfer haritası, yaklaşık bir değer veriyorsa süreç, modelle olan *farktır*. O zaman öngörü şöyledir:

```math
\hat x_k^-=m_k+\varphi\,(\hat x_{k-1}-m_{k-1}) . \tag{5.17}
```

Durum modeldeki değişimleri izler, fark ise korelasyon süresiyle sönüp gider.

Kısa bir simülasyon varyansları doğruluyor:

```python
rng = np.random.default_rng(5)
dt, steps, paths = 30.0, 120, 20000                # one hour
q, sigma, tau = 1e-4, 0.06, 300.0
walk = np.cumsum(q * np.sqrt(dt) * rng.normal(size=(steps, paths)), axis=0)
phi = np.exp(-dt / tau)
gm = np.empty((steps, paths))
gm[0] = sigma * rng.normal(size=paths)
for k in range(1, steps):
    gm[k] = phi * gm[k - 1] + sigma * np.sqrt(1 - phi**2) * rng.normal(size=paths)
print(f"random walk after 1 h : {1e3 * walk[-1].std():.2f} mm, formula {1e3 * q * np.sqrt(3600):.2f} mm")
print(f"Gauss-Markov          : {1e3 * gm[-1].std():.1f} mm, formula {1e3 * sigma:.1f} mm")
print(f"correlation over 300 s: {np.mean(gm[-1] * gm[-11]) / sigma**2:.3f}, formula {np.exp(-1):.3f}")
```

```text
random walk after 1 h : 5.96 mm, formula 6.00 mm
Gauss-Markov          : 60.1 mm, formula 60.0 mm
correlation over 300 s: 0.366, formula 0.368
```

*Başka modeller.* Hız da ayrı bir durumsa (konum, hız) için geçiş matrisi $\boldsymbol\Phi=\begin{pmatrix}1&\Delta t\cr0&1\end{pmatrix}$ olur ve süreç gürültüsü öngörülemeyen
ivmeleri tanımlar (alıştırma 5.6). Dinamiği bilinen araçlar için bu yararlıdır. Araç, modelin beklemediği bir şey yaptığında ise tehlikelidir.

## 5.6 Yeniden başlatılan durumlar

Alıcı saati kendi geçmişinden hiçbir bilgi almaz. Hareketi hakkında bir şey varsaymak istemiyorsak hareketli bir alıcının konumu için, faz kesintiye uğradıktan sonra da uydunun
ambiguity'si için aynısı geçerlidir. Böyle bir $i$ durumu *yeniden başlatılır*. Güncellemeden önce:

* değeri yerine yaklaşık bir değer konur,
* varyansı büyük bir $V$ sayısına eşitlenir,
* öteki bütün durumlarla kovaryansları sıfırlanır.

(5.2) diliyle söylersek, $\boldsymbol\Phi$ matrisinin $i$ numaralı satırı sıfırdır ve $S_{ii}=V$ olur. O zaman (5.5) tam olarak bunu verir: $\boldsymbol\Phi\mathbf Q\boldsymbol\Phi^\top$
matrisinin $i$ numaralı satırı ve sütunu sıfırdır, köşegene de $V$ eklenir.

**Yaklaşık değer önemli mi?** Bu değer, ağırlığı $1/V$ olan bir ölçü gibi girer. Veri, durumu $\sigma_d$ standart sapmasıyla belirliyorsa yaklaşık değerin hatasından sonuçta
$\sigma_d^2/V$ oranı kalır. $V=(100\ \mathrm m)^2$ olan ve verinin 1 m'ye kadar belirlediği bir saat, yaklaşık değerin hatasının $10^{-4}$ katını devralır. Yaklaşık değer aynı veriden
geliyorsa (örneğin epokun kod ölçülerinin medyanı) en çok birkaç metre yanlıştır ve geriye bir milimetreden azı kalır. Aslına bakılırsa o zaman veri iki kez kullanılmış olur. Bu
kadar küçük bir ağırlıkta bunun önemi yoktur.

**Eliminasyonla ilişkisi.** $V\to\infty$ için durum, bu epokun serbest bir bilinmeyenidir. O zaman öteki durumların güncellemesi, sanki bu bilinmeyen epokun normal denklemlerinden
elimine edilmiş (4.11 kısmı) ya da uydular arasında farklar alınmış gibi olur. Yeni bir bilinmeyen bir ölçüye mal olur. Beş yeni bilinmeyeni (üç koordinat, bir saat, bir
ambiguity) olan bir kinematik epokun geri kalan durumlara bir şey öğretebilmesi için beşten fazla ölçü gerekir.

**$V$ ne kadar büyük olmalı?** Yaklaşık değerin hatasına göre büyük, bilgisayar aritmetiği için ise yeterince küçük olmalıdır: $V=10^4$ m² ve $10^{-5}$ m²'lik faz ölçülerinde sayılar
arasında on üzeri dokuz kat fark vardır, elde ise 16 basamak bulunur. $10^{12}$ gibi değerler hiç yer bırakmazdı.

Hesabın nasıl yapıldığı da önemlidir. Aşağıdaki örnekte yeni bir konum ($V=10^4$ m²) ve 2 cm'ye kadar bilinen bir büyüklük, iki kodla (0.3 m) ve iki fazla (3 mm) ölçülüyor.
Kazançtaki $\mathbf D$ matrisi neredeyse tekildir (singular), çünkü dört ölçünün hepsi konumun devasa belirsizliğini paylaşır.

```python
A2 = np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 0.0], [1.0, 1.0]])
R2, Q0 = np.diag([0.09, 9e-6, 0.09, 9e-6]), np.diag([1e4, 4e-4])
D2, I2 = A2 @ Q0 @ A2.T + R2, np.eye(2)
exact = np.linalg.inv(np.linalg.inv(Q0) + A2.T @ np.linalg.inv(R2) @ A2)       # (5.6)
gains = {"gain with the inverse of D": Q0 @ A2.T @ np.linalg.inv(D2), "gain with solve           ": np.linalg.solve(D2, A2 @ Q0).T}


def judge(Q):
    error = abs(Q[0, 0] / exact[0, 0] - 1)                                     # variance of the position
    return "right to 6 digits" if error < 1e-6 else "useless" if error > 0.1 else "inaccurate"


for name, K in gains.items():
    short = Q0 - K @ (A2 @ Q0)                                                 # (5.8)
    joseph = (I2 - K @ A2) @ Q0 @ (I2 - K @ A2).T + K @ R2 @ K.T               # (5.9)
    print(f"{name}: short form {judge(short)}, Joseph form {judge(joseph)}")
```

```text
gain with the inverse of D: short form useless, Joseph form right to 6 digits
gain with solve           : short form right to 6 digits, Joseph form right to 6 digits
```

$\mathbf D$ matrisinin tersi açıkça alınınca kısa biçim konum için işe yaramaz bir varyans veriyor (bu satırlar yazılırken %150 yanlıştı; değer bilgisayarın yuvarlamasına
bağlıdır). Tersini almak yerine denklem sistemini çözmek bunu önlemeye yeter. Joseph biçimi o durumda bile iyidir, çünkü (5.10) eşitliğinin gösterdiği gibi kazançtaki hata
yalnızca ikinci mertebeden girer.

**Artık ölçülmeyen durumlar.** Batmış bir uydunun ambiguity'si durum vektöründe kalabilir. Bellek ve zaman harcar, ama ötekilerle korelasyonu sürer ve onlar iyileştikçe
değeri de iyileşebilir.

## 5.7 Innovation'lar

Ölçü ile öngörü arasındaki farka **innovation** (yenilik) denir, çünkü ölçüde yeni olan şey budur ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 24. bölüm):

```math
\mathbf d_k=\mathbf y_k-\mathbf A_k\hat{\mathbf x}_k^-,\qquad \mathbf D_k=\mathbf A_k\mathbf Q_k^-\mathbf A_k^\top+\mathbf R_k . \tag{5.18}
```

$\mathbf D_k$ bunun kovaryansıdır: ölçülere aktarılan öngörü hatası artı ölçünün gürültüsü. Zaten kazançta tersi alınan matris de budur.

Model doğruysa farklı epokların innovation'ları korelasyonsuzdur. Nedeni şudur: $\mathbf d_k$, $\mathbf A_k(\mathbf x_k-\hat{\mathbf x}_k^-)$ ve $\mathbf e_k$ hatalarından oluşur. En iyi
kestirimin hatası, onu elde etmek için kullanılan her şeyle korelasyonsuzdur (şekil 4.1'deki dik açı budur); yoksa kestirim iyileştirilebilirdi. Demek ki $\mathbf d_k$ önceki
bütün ölçülerle, dolayısıyla önceki bütün innovation'larla korelasyonsuzdur. Sürüklenme (drift) ya da uzun dalgalar gösteren bir innovation dizisi bize modelin yanlış
olduğunu söyler.

Innovation'ın normalleştirilmiş karesi, İngilizce metinlerdeki adıyla *normalised innovation squared*, şöyledir:

```math
\mathrm{NIS}_k=\mathbf d_k^\top\mathbf D_k^{-1}\mathbf d_k \tag{5.19}
```

Bu büyüklük, serbestlik derecesi ölçü sayısına eşit olan bir ki-kare dağılımına uyar (4.7 kısmı). Çok sayıda epok üzerinden alınan ortalaması, epok başına ölçü sayısına bölününce 1 vermelidir.
Bu, filtrenin varyans faktörüdür. (O zaman yeniden başlatılan durumların yaklaşık değerleri de gerçekten $V$ varyansının söylediği kadar belirsiz olmalıdır; 5.13 kısmı böyle olmadığı bir durumu
gösteriyor.) 1'den çok büyük değerler, varsayılan gürültünün fazla küçük olduğu ya da bir şeyin modellenmediği anlamına gelir.

**Testler.** Tek bir ölçü güncellemeden *önce* $d_i/\sqrt{D_{ii}}$ ile ya da güncellemeden *sonra* şu residual ile test edilebilir:

```math
\hat{\mathbf v}_k=\mathbf y_k-\mathbf A_k\hat{\mathbf x}_k=(\mathbf I-\mathbf A_k\mathbf K_k)\,\mathbf d_k=\mathbf R_k\mathbf D_k^{-1}\mathbf d_k . \tag{5.20}
```

Güncellemeden önceki test, durumu korur, ama hassas bir öngörü ister. Saat ve konum her epokta yeniden başlatılıyorsa tek bir ölçünün öngörüsü metrelerce belirsizdir ve
$\sqrt{D_{ii}}$ o kadar büyük olur ki fazdaki 20 cm'lik bir sıçrama görünmez kalır. Bilgi yine de oradadır, $\mathbf D$ matrisinin korelasyonlarındadır: Bütün uydular aynı saati
paylaşır. Bu bilgi güncellemeden sonra görünür hale gelir. Bu yüzden konumu yeniden başlatan programlar residual'ları güncellemeden sonra test eder. Biri fazla büyükse
güncelleme geri alınır, ölçü çıkarılır (ya da ambiguity'si yeniden başlatılır) ve güncelleme yinelenir. [14. bölüm](14-data-quality.md) bunu ayrıntılı olarak ele alıyor.

## 5.8 Doğrusal olmayan ölçüler: genişletilmiş filtre

4.9 kısmındaki gibi $\mathbf y=\mathbf f(\mathbf x)+\mathbf e$ gözlem denkleminin yerine teğeti konur, ama bu kez öngörü noktasında:

```math
\mathbf d_k=\mathbf y_k-\mathbf f(\hat{\mathbf x}_k^-),\qquad \mathbf A_k=\left.\frac{\partial\mathbf f}{\partial\mathbf x}\right|_{\hat{\mathbf x}_k^-},\qquad \hat{\mathbf x}_k=\hat{\mathbf x}_k^-+\mathbf K_k\mathbf d_k . \tag{5.21}
```

Buna *genişletilmiş Kalman filtresi* (extended Kalman filter) denir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm). Innovation tam modelle hesaplanır, teğeti yalnızca kazanç ve
kovaryans kullanır. Genel problemlerde genişletilmiş filtre başarısız olabilir, çünkü bir epok içinde iterasyon yoktur. GNSS'te uzaklıklar o kadar büyüktür ki teğetin hatası
$d^2/(2\rho)$ kadardır. Öngörülen konumdaki 1 m hata için bu $2.5\times10^{-8}$ m, 100 m için 0.25 mm eder. Başlangıç değeri olarak tek noktadan konum belirlemenin (SPP) sonucu yeterince iyidir. Konum yeniden
başlatılırken yaklaşık değeri aynı epokun kod çözümü olmalıdır, hızlı bir aracın çoktan uzaklaştığı çok önceki bir epokun konumu değil.

## 5.9 Süreç gürültüsü nasıl seçilir

Süreç gürültüsünün azı da çoğu da zararlıdır, ama farklı biçimde. En basit durum bunu gösterir: tek bir durum, epok başına varyansı $s$ olan bir random walk, $r$ varyansıyla doğrudan
ölçülüyor. Bir süre sonra filtre, öngörünün eklediği varyansın güncellemenin giderdiğine eşit olduğu bir **kararlı duruma** (steady state) ulaşır. (5.11) ve $Q^-=Q+s$ ile:

```math
Q=\frac{(Q+s)\,r}{Q+s+r}\quad\Rightarrow\quad Q^2+sQ-sr=0\quad\Rightarrow\quad Q=\frac{-s+\sqrt{s^2+4sr}}{2} . \tag{5.22}
```

Kazanç $K=Q/r$ olur (bu (5.11)'den çıkar, $K=Q^-/(Q^-+r)=Q/r$). Olağan durum olan $s\ll r$ için $Q\approx\sqrt{sr}$ olur ve:

```math
K\approx\sqrt{s/r} . \tag{5.23}
```

Kestirim her epokta ölçüye doğru, aradaki farkın $K$ katı kadar ilerler. Filtre yaklaşık $1/K$ epok üzerinden ortalama alır. Varyansı 100 kat büyük bir süreç gürültüsü bu belleği 10 kat kısaltır.

**Çok az gürültünün bedeli: geride kalma (lag).** Gerçek durum epok başına $g$ kadar düzgün ilerlesin; random walk bunu beklemez. Bir güncellemeden sonraki hata $\varepsilon$ (gerçek
eksi kestirim) ise bir sonrakinden önceki hata $\varepsilon+g$ olur ve güncelleme bunun $1-K$ katını bırakır: $\varepsilon'=(1-K)(\varepsilon+g)$. Uzun vadede
$\varepsilon'=\varepsilon$ olur, öyleyse:

```math
\varepsilon=\frac{1-K}{K}\,g . \tag{5.24}
```

$K=0.05$ ile kestirim 19 epok geride kalır. Hesaplanan standart sapmanın bundan hiç haberi yoktur.

![Yavaş değişen bir büyüklüğün üç farklı süreç gürültüsüyle simüle edilmiş filtre kestirimleri](figures/ch05-process-noise.svg)

*Şekil 5.2. Simülasyon: Bir büyüklük düzgün biçimde artıyor, sonra sabit kalıyor. Süreç gürültüsü çok azsa: düzgün, ama çok geride. Çok fazlaysa: Kestirim, gürültülü ölçülerin kopyasından
pek farklı değil. Arada akla yatkın bir orta yol var.*

```python
def steady(s, r, epochs, rate):
    """Lag, variance and gain of a filter with random-walk noise for a steady motion."""
    x, Q, truth = 0.0, r, 0.0
    for _ in range(epochs):
        truth += rate
        Q = Q + s
        K = Q / (Q + r)
        x, Q = x + K * (truth - x), (1 - K) * Q
    return truth - x, Q, K


r = 0.01**2                                         # observation: 1 cm
rate = 0.0002                                       # 0.2 mm per epoch, 24 mm per hour
for q in (1e-5, 1e-4, 1e-3):
    s = q**2 * 30.0                                 # 30 s sampling
    lag, Q, K = steady(s, r, 4000, rate)
    formula = (-s + np.sqrt(s**2 + 4 * s * r)) / 2
    print(f"q = {q:.0e}: gain {K:.4f}, sigma {1e3 * np.sqrt(Q):.2f} mm (formula {1e3 * np.sqrt(formula):.2f}), "
          f"lag {1e3 * lag:.2f} mm (formula {1e3 * rate * (1 - K) / K:.2f})")
```

```text
q = 1e-05: gain 0.0055, sigma 0.74 mm (formula 0.74), lag 36.41 mm (formula 36.41)
q = 1e-04: gain 0.0533, sigma 2.31 mm (formula 2.31), lag 3.55 mm (formula 3.55)
q = 1e-03: gain 0.4179, sigma 6.46 mm (formula 6.46), lag 0.28 mm (formula 0.28)
```

**Pratik öğüt.** $q$ değerini, büyüklük hakkında bilinenlerden seçin: Bir saatte ne kadar değişir? Yükselen bir uydunun iyonosfer gecikmesi gibi düzgün değişen bir büyüklük, filtrenin
belleği boyunca olan *düzgün* değişimi karşılayacak bir gürültü ister; oysa böyle bir hareket hiç de random walk değildir. Kuşkuya düşerseniz gürültüyü fazla büyük tarafta
seçin. O zaman kestirim biraz daha gürültülü olur, ama yanlış bir biçime zorlanmaz ve hata öteki durumlara sızmaz.

Bu yalnızca kuramsal bir tehlike değildir. pygnsslab ile ölçülen: 24 saatlik uncombined konumlamada eğik iyonosfer gecikmelerinin gürültüsü 4'ten 20
$\mathrm{mm}/\sqrt{\mathrm s}$ değerine çıkarıldı. Sekiz istasyonun yükseklik hatası (RMS) bir günde 6.4 mm'den 4.7 mm'ye, güneş etkinliğinin yüksek olduğu bir günde ise 11.9 mm'den
6.6 mm'ye indi. Küçük değer beş dakikada yalnızca 7 cm'lik bir değişime izin verir. Gerçek gecikmeler bu sürede birkaç santimetreden desimetrelere kadar değişir; geri kalanı
yüksekliğe ve troposfere gitmişti (depodaki `ppp_ar_convergence` çalışması).

## 5.10 Eksiksiz bir örnek: kod, faz ve bilinmeyen bir sabit

Aşağıdaki küçük model hassas konum belirlemenin özünü içeriyor. Hareketli bir alıcının tek bir $h$ koordinatı her epokta iki yolla ölçülüyor: *kod* ile doğrudan ama kaba,
*faz* ile hassas; fazda ise bilinmeyen bir $A$ sabiti, yani ambiguity bulunuyor:

```math
\begin{aligned} P_k&=h_k+e_{P,k}, & \sigma_P&=0.5\ \mathrm m\\ L_k&=h_k+A+e_{L,k}, & \sigma_L&=0.005\ \mathrm m\end{aligned} \tag{5.25}
```

Hareket hakkında hiçbir şey varsaymıyoruz, bu yüzden $h$ her epokta yeniden başlatılıyor. $A$ sabittir. Ne bekleyebiliriz? $L_k-P_k=A+e_{L,k}-e_{P,k}$ farkı $h$ içermez ve her
epok $A$ için kod doğruluğunda bir ölçü verir. $k$ epok sonra:

```math
\sigma_A(k)\approx\frac{\sigma_P}{\sqrt k},\qquad \sigma_h(k)\approx\frac{\sigma_P}{\sqrt k}, \tag{5.26}
```

Çünkü $h_k=L_k-A$ değeri de $A$ kadar belirsizdir. İşte **yakınsama** (convergence) budur: Konum her seferinde yepyeni olduğu halde epoktan epoka iyileşir, çünkü *sabit* giderek daha iyi bilinir. Epoklar
arasındaki bağıl hareket ise baştan beri hassastır, çünkü $h_k-h_j$ iki fazın farkıdır.

```python
n, sp, sl, A_true = 120, 0.5, 0.005, 7.3
time = np.arange(n)
h_true = 2.0 * np.sin(time / 8.0)                  # the receiver moves up and down
rng = np.random.default_rng(28)
P = h_true + sp * rng.normal(size=n)
L = h_true + A_true + sl * rng.normal(size=n)
A = np.array([[1.0, 0.0], [1.0, 1.0]])             # code and phase; states h and A
R = np.diag([sp**2, sl**2])
V = 100.0**2


def run_filter(P, L, q=0.0):
    """Forward filter; stores prediction and filtered state of every epoch."""
    x, Q = np.array([P[0], L[0] - P[0]]), np.diag([V, V])
    store, nis = [], []
    for k in range(len(P)):
        if k:
            Q[1, 1] += q**2                         # process noise of the ambiguity
            x[0], Q[0, :], Q[:, 0], Q[0, 0] = P[k], 0.0, 0.0, V      # position set up anew
        x_pred, Q_pred = x.copy(), Q.copy()
        x, Q, d, D = update(x, Q, np.array([P[k], L[k]]), A, R)
        store.append((x_pred, Q_pred, x.copy(), Q.copy()))
        nis.append(d @ np.linalg.solve(D, d))
    return store, np.array(nis)


store, nis = run_filter(P, L)
print("epoch  error of h [m]  sigma of h [m]  formula (5.26)")
for k in (0, 3, 15, 63, 119):
    x, Q = store[k][2:]
    print(f"{k + 1:5d}  {x[0] - h_true[k]:14.3f}  {np.sqrt(Q[0, 0]):14.3f}  {sp / np.sqrt(k + 1):14.3f}")
moved = (store[100][2][0] - store[99][2][0]) - (h_true[100] - h_true[99])
print(f"error of the change of h from epoch 100 to 101: {1e3 * moved:.1f} mm")
```

```text
epoch  error of h [m]  sigma of h [m]  formula (5.26)
    1          -0.603           0.500           0.500
    4          -0.235           0.250           0.250
   16          -0.018           0.125           0.125
   64           0.004           0.063           0.062
  120           0.019           0.046           0.046
error of the change of h from epoch 100 to 101: 1.3 mm
```

Duran bir alıcı farklı davranır: Konumu da sabittir, bütün epoklar doğrudan katkı yapar ve çok uydulu gerçek durumda değişen geometri konumu ambiguity'lerden ayırır. Statik
çözümlerin daha doğru olmasının nedeni budur ([15. bölüm](15-precise-point-positioning.md)).

## 5.11 Smoothing: gelecekten yararlanmak

Örneğin son epokundan sonra ambiguity, ilk epoktan sonrakine göre on kat daha iyi bilinir. İlk epokun konumu bundan yararlanabilirdi: $h_1=L_1-A$. Ama filtre geriye bakmaz.
**Smoother** saklanan sonuçları sondan başa doğru dolaşır ve sonraki bilgiyi önceki her epoka taşır.

**Bir araç.** $\mathbf a$ ve $\mathbf b$ birlikte normal dağılmış olsun; ortalamaları $\boldsymbol\mu_a,\boldsymbol\mu_b$, kovaryansları
$\mathbf C_{aa},\mathbf C_{ab},\mathbf C_{bb}$ olsun. $\mathbf b$ bilinir hale gelirse $\mathbf a$ hakkında ne biliriz? $\mathbf G=\mathbf C_{ab}\mathbf C_{bb}^{-1}$ ile
$\mathbf a'=\mathbf a-\mathbf G\mathbf b$ vektörünü oluşturuyoruz. Bunun $\mathbf b$ ile kovaryansı $\mathbf C_{ab}-\mathbf G\mathbf C_{bb}=\mathbf 0$ olur. Birlikte normal
dağılmış büyüklüklerde korelasyonsuz olmak bağımsız olmak demektir; bu yüzden $\mathbf b$ bize $\mathbf a'$ hakkında hiçbir şey söylemez.
$\mathbf a=\mathbf a'+\mathbf G\mathbf b$ eşitliğinden şu çıkar:

```math
E(\mathbf a\mid\mathbf b)=\boldsymbol\mu_a+\mathbf G(\mathbf b-\boldsymbol\mu_b),\qquad \mathrm{Cov}(\mathbf a\mid\mathbf b)=\mathbf C_{aa}-\mathbf G\mathbf C_{bb}\mathbf G^\top . \tag{5.27}
```

**Art arda iki durum.** $k$ epokuna kadar olan bütün ölçüler verilmişken $\mathbf x_k$ durumunun ortalaması $\hat{\mathbf x}_k$, kovaryansı $\mathbf Q_k$ olur. Sonraki durum
$\mathbf x_{k+1}=\boldsymbol\Phi\mathbf x_k+\mathbf w$ ile verilir. İkisinin birlikte ortalaması ve kovaryansı şöyledir:

```math
\text{ortalama}\ \begin{pmatrix}\hat{\mathbf x}_k\\ \hat{\mathbf x}_{k+1}^-\end{pmatrix},\qquad \text{kovaryans}\ \begin{pmatrix}\mathbf Q_k&\mathbf Q_k\boldsymbol\Phi^\top\\ \boldsymbol\Phi\mathbf Q_k&\mathbf Q_{k+1}^-\end{pmatrix}. \tag{5.28}
```

**Sonraki durum bilinseydi.** $\mathbf a=\mathbf x_k$ ve $\mathbf b=\mathbf x_{k+1}$ alınca (5.27) şunu verir:

```math
E(\mathbf x_k\mid\mathbf x_{k+1})=\hat{\mathbf x}_k+\mathbf G_k(\mathbf x_{k+1}-\hat{\mathbf x}_{k+1}^-),\qquad \mathbf G_k=\mathbf Q_k\boldsymbol\Phi^\top(\mathbf Q_{k+1}^-)^{-1}, \tag{5.29}
```

Bunun kovaryansı $\mathbf Q_k-\mathbf G_k\mathbf Q_{k+1}^-\mathbf G_k^\top$ olur. $k+1,k+2,\dots$ epoklarının ölçüleri buna hiçbir şey eklemezdi: Bunlar $\mathbf x_k$ durumuna
yalnızca $\mathbf x_{k+1}$ üzerinden bağlıdır.

**Ama sonraki durum yalnızca kestirilmiştir.** Elimizde bütün ölçülerden elde edilmiş $\hat{\mathbf x}_{k+1}^{s}$ smoothing kestirimi ve
onun $\mathbf Q_{k+1}^{s}$ kovaryansı vardır. (5.29) ifadesinin bu dağılım üzerinden ortalamasını alıyoruz. Ortalama, bu ifadede $\hat{\mathbf x}_{k+1}^s$ kullanılınca elde edilir. Kovaryans ise iki parçadan oluşur:
$\mathbf x_{k+1}$ bilindiğinde de kalan kısım ve $\mathbf x_{k+1}$ belirsizliğinin $\mathbf G_k$ ile aktarılan kısmı:

```math
\begin{aligned}
\hat{\mathbf x}_k^{s}&=\hat{\mathbf x}_k+\mathbf G_k\,(\hat{\mathbf x}_{k+1}^{s}-\hat{\mathbf x}_{k+1}^{-})\\
\mathbf Q_k^{s}&=\mathbf Q_k+\mathbf G_k\,(\mathbf Q_{k+1}^{s}-\mathbf Q_{k+1}^{-})\,\mathbf G_k^\top
\end{aligned} \tag{5.30}
```

Bu, Rauch, Tung ve Striebel'in yineleme bağıntısıdır ([Rauch vd., 1965][rauch-1965]). Smoothing uygulanmış durumun filtrelenmiş durumla aynı olduğu son epoktan başlar ve ilk epoka
doğru geriye gider. Hiçbir ölçüye yeniden dokunulmaz. Yalnızca saklanan öngörüler ve filtrelenmiş durumlar gerekir. İlk satırdaki parantez, geleceğin bize $k+1$ epoku hakkında
öngörünün ötesinde öğrettiği şeydir; $\mathbf G_k$ bunu $k$ epokuna çevirir. $\mathbf Q_{k+1}^s$ hiçbir zaman $\mathbf Q_{k+1}^-$ matrisinden büyük olmadığından smoothing hiçbir
varyansı büyütmez.

**İki özel durum.** Süreç gürültüsü olmayan bir durum için ($\boldsymbol\Phi=\mathbf I$, $\mathbf S=\mathbf 0$) $\mathbf G_k=\mathbf Q_k\mathbf Q_k^{-1}=\mathbf I$ olur ve smoothing
sonucu bütün epoklarda aynıdır: son filtrelenmiş durum. Beyaz gürültüde $\boldsymbol\Phi=\mathbf 0$ ve $\mathbf G_k=\mathbf 0$ olur: Bir epoktan ötekine hiçbir şey geçmez.

## 5.12 Yeniden başlatılan durumlarla smoothing

Konum belirlemede iki durum da aynı durum vektöründe birlikte görülür. Saat ve kinematik konum yeniden başlatılır, ambiguity'ler ve troposfer taşınır. $k+1$ epokunun durumlarını
taşınanlar ($c$) ve yeniler ($n$) diye ayıralım. O zaman:

```math
\boldsymbol\Phi=\begin{pmatrix}\boldsymbol\Phi_c\\\mathbf 0\end{pmatrix},\qquad
\mathbf Q_{k+1}^-=\begin{pmatrix}\mathbf Q_{cc}^-&\mathbf 0\\\mathbf 0&\mathbf V\end{pmatrix},\qquad
(\mathbf Q_{k+1}^-)^{-1}=\begin{pmatrix}(\mathbf Q_{cc}^-)^{-1}&\mathbf 0\\\mathbf 0&\mathbf V^{-1}\end{pmatrix}. \tag{5.31}
```

Yeni durumların taşınanlarla kovaryansı *öngörüde*, yani $k+1$ epokunun güncellemesinden önce sıfırdır. Bunu (5.29)'da yerine koyunca:

```math
\mathbf G_k=\bigl(\mathbf Q_k\boldsymbol\Phi_c^\top(\mathbf Q_{cc}^-)^{-1}\quad\mathbf 0\bigr). \tag{5.32}
```

Yeni durumların sütunları sıfırdır. Beklediğimiz de budur: Saatin $k+1$ epokunda ne çıktığı, $k$ epoku hakkında hiçbir şey söylemez. Bu yüzden yalnızca taşınan durumları
karşılaştırmak gerekir:

```math
\hat{\mathbf x}_k^{s}=\hat{\mathbf x}_k+\mathbf G_c\,(\hat{\mathbf x}_{c,k+1}^{s}-\hat{\mathbf x}_{c,k+1}^{-}),\qquad \mathbf G_c=\mathbf Q_k\boldsymbol\Phi_c^\top(\mathbf Q_{cc}^-)^{-1}, \tag{5.33}
```

Kovaryans için de aynısı geçerlidir. $\mathbf G_c$ matrisinde $k$ epokunun *bütün* durumları için satır bulunduğuna dikkat edin. $k$ epokunun konumu taşınmadığı halde o da düzeltilir:
güncellemeden sonraki $\mathbf Q_k$ matrisinde ambiguity'lerle olan korelasyonu sayesinde. Ambiguity, $k$ epokunda sanılandan 30 cm büyük çıkarsa konum da 30 cm kayar.

Uygulama için üç not:

* Sadeleşeceklerine güvenmek yerine *yeni durumları dışarıda bırakın*. Aynı matriste yeni durumlar için $10^4$ m², ambiguity'ler için $10^{-6}$ m² varyans varsa matrisin tersi alınırken basamak
  yitirilir ve binlerce adımdan sonra ambiguity'lerin kovaryansı bozulur.
* *Durumların kümesi değişir.* Uydular doğar ve batar, bu yüzden iki epokun matrisleri farklı boyuttadır. (5.33) formülüne yalnızca iki epokta da bulunan ve taşınmış olan durumlar girer.
* *Bellek.* Her epok için öngörü ve filtrelenmiş durum saklanır, her biri $n\times n$ boyutlu bir kovaryans matrisiyle. Sayı başına 8 bayt ile bu $16n^2$ bayt eder. 25 durumda epok başına
  10 kB, 2880 epoklu bir gün için 29 MB olur; saniyede bir epokla 0.9 GB olurdu.

Örnek devam ediyor. Fonksiyon (5.33) formülünü izliyor; taşınan tek durum ambiguity:

```python
def smooth(store):
    xs, Qs = store[-1][2:]
    out = [(xs, Qs)]
    for k in range(len(store) - 2, -1, -1):
        x_pred, Q_pred = store[k + 1][:2]             # prediction of the later epoch
        x, Q = store[k][2:]
        G = Q[:, 1:] @ np.linalg.inv(Q_pred[1:, 1:])  # carried state: the ambiguity (index 1)
        Qs = Q + G @ (Qs[1:, 1:] - Q_pred[1:, 1:]) @ G.T
        xs = x + G @ (xs[1:] - x_pred[1:])
        out.append((xs, Qs))
    return out[::-1]


smoothed = smooth(store)
print("epoch   filter: error, sigma [m]   smoother: error, sigma [m]")
for k in (0, 3, 15, 63, 119):
    (x, Q), (xs, Qs) = store[k][2:], smoothed[k]
    print(f"{k + 1:5d}   {x[0] - h_true[k]:13.3f} {np.sqrt(Q[0, 0]):6.3f}    {xs[0] - h_true[k]:15.3f} {np.sqrt(Qs[0, 0]):6.3f}")
```

```text
epoch   filter: error, sigma [m]   smoother: error, sigma [m]
    1          -0.603  0.500              0.016  0.046
    4          -0.235  0.250              0.011  0.046
   16          -0.018  0.125              0.020  0.046
   64           0.004  0.063              0.024  0.046
  120           0.019  0.046              0.019  0.046
```

![Filtrelenmiş ve smoothing uygulanmış koordinatın epoklar boyunca hatası, standart sapmalarıyla birlikte](figures/ch05-smoother.svg)

*Şekil 5.3. 5.10 kısmındaki simülasyon örneği. Filtre $\sigma_P/\sqrt k$ ile yakınsar (gölgeli alan: standart sapması). Smoothing uygulanmış çözüm her yerde son epokun doğruluğundadır. Geriye
kalan hatası neredeyse sabittir, çünkü bu hata tek bir ambiguity'nin hatasıdır.*

Smoothing uygulanmış çözümde yakınsama dönemi yoktur. Bütün epoklar son epok kadar iyidir.

## 5.13 Filtre en küçük karelerdir

Bu bölümdeki hiçbir şey en küçük karelerin ötesine geçmez ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm). *Bütün* epokların *bütün* durumlarını tek bir büyük
vektöre koyup (5.2) geçişini sanal ölçüler (pseudo-observation) olarak da yazabiliriz (4.10 kısmı):

```math
\mathbf 0=\mathbf x_{k+1}-\boldsymbol\Phi\mathbf x_k-\mathbf w_{k+1},\qquad \text{kovaryans}\ \mathbf S_{k+1} . \tag{5.34}
```

Bütün epokların ölçüleri ve başlangıç değerleriyle birlikte bu, sıradan bir dengeleme (adjustment) problemidir. Çözümü bütün epokların *smoothing uygulanmış* durumudur, çünkü o zaman her durum bütün ölçüleri kullanır. Bu
çözümde son epokun durumu *filtrelenmiş* durumdur, çünkü son epokun geleceği yoktur. Filtre geçmişin durumlarını birer birer elimine eder (4.11 kısmı), smoother ise sonuçları geriye doğru yerine
koyar. Sayısal kanıtı aşağıda; bu kez ambiguity için bir miktar süreç gürültüsü de var:

```python
m, q = 40, 0.02
fs, _ = run_filter(P[:m], L[:m], q)
sm = smooth(fs)

rows, rhs, weights = [], [], []
def add(columns, value, sigma):
    row = np.zeros(2 * m)
    for c, f in columns:
        row[c] = f
    rows.append(row); rhs.append(value); weights.append(1 / sigma**2)

for k in range(m):                                  # unknowns: h_k in column 2k, A_k in column 2k + 1
    add([(2 * k, 1.0)], P[k], sp)                   # code
    add([(2 * k, 1.0), (2 * k + 1, 1.0)], L[k], sl) # phase
    add([(2 * k, 1.0)], P[k], 100.0)                # approximate value of the new position
    if k:
        add([(2 * k + 1, 1.0), (2 * k - 1, -1.0)], 0.0, q)            # process noise of the ambiguity
add([(1, 1.0)], L[0] - P[0], 100.0)                 # initial ambiguity
B, W = np.array(rows), np.array(weights)
Qb = np.linalg.inv((B.T * W) @ B)
batch = (Qb @ (B.T * W) @ np.array(rhs)).reshape(m, 2)
print("batch and smoother differ by less than 1 nm:", np.abs(batch - np.array([s[0] for s in sm])).max() < 1e-9)
print("batch and filter at the last epoch, too    :", np.abs(batch[-1] - fs[-1][2]).max() < 1e-9)
print(f"sigma of h at epoch 10: batch {np.sqrt(Qb[18, 18]):.5f}, smoother {np.sqrt(sm[9][1][0, 0]):.5f}, filter {np.sqrt(fs[9][3][0, 0]):.5f} m")
```

```text
batch and smoother differ by less than 1 nm: True
batch and filter at the last epoch, too    : True
sigma of h at epoch 10: batch 0.09132, smoother 0.09132, filter 0.16170 m
```

Dengelemenin 80 denklemi birden çözmesi gerekti, gerçek bir gün için bu yüz binlerce denklem olurdu. Filtrede ise hiçbir zaman ikiden fazlası bulunmadı. Başarısının nedeni budur.

Peki innovation'lar? Yukarıdaki örnek için:

```python
print(f"mean of NIS / number of observations: {nis[1:].mean() / 2:.2f}")
wrong = run_filter(P + 0.5 * np.sin(time / 15.0), L)[1]       # code errors that vary slowly
print(f"with slow code errors of 0.5 m      : {wrong[1:].mean() / 2:.2f}")
```

```text
mean of NIS / number of observations: 0.51
with slow code errors of 0.5 m      : 0.68
```

İlk sayı 1/2 ile uyumludur. Neden 1 değil? Yeni konumun yaklaşık değeri aynı epokun kod ölçüsüdür. Bu değer $V$ varyansının iddia ettiğinden çok daha iyidir ve kodun innovation'ı tam olarak sıfırdır.
Yani innovation'ın bu kısmının hiçbir katkısı olmaz ve epok başına iki ölçüden yalnızca biri test edilmiş olur. Gerçekten 100 m saçılan yaklaşık değerlerle ortalama 1 olurdu. Yansımaların yol
açtığı gibi yavaş değişen ek hatalarda sayı daha büyüktür. Bu durumda filtre varsayımlarının yanlış olduğunu *görür*. Yavaş hatalar sabit olsaydı ambiguity'nin içinde iz bırakmadan
kaybolurlardı.

## 5.14 İleri yönlü mü, smoothing uygulanmış mı?

* **Gerçek zamanda** yalnızca filtre kullanılabilir. Sonuçları yakınsamadan sonra iyidir; bütün uyduların kesildiği her durumdan sonra baştan başlar.
* **Sonradan işlemede** hareketli bir alıcı için smoother neredeyse her zaman daha iyi seçimdir.
* **Duran bir alıcıda** son konum, filtrenin bütün veriyi kullanmış olan son durumudur. Smoother bunu iyileştirmez.

pygnsslab ile ölçülen (`baselines` çalışması): konumu bilinen dört istasyon, 23 ila 71 km uzaktaki bir base'e göre, hareket ediyorlarmış gibi, hiçbir bilgi olmadan başlayan iki saatlik pencerelerle
işlendi. Bütün epokların RMS değeri; bulunabildikleri yerde ambiguity'ler tam sayı olarak:

| | doğu | kuzey | yukarı | ambiguity'leri tam sayı olan epoklar |
|---|---|---|---|---|
| filtre | 25.5 mm | 20.6 mm | 57.3 mm | %87.8 |
| smoothing | 4.2 mm | 5.7 mm | 13.6 mm | %100.0 |

Fark neredeyse tamamen her pencerenin ilk dakikalarından gelir; filtre o sırada ambiguity'leri henüz bilmez. Zaten iyi olan epoklar çok az iyileşir.

**Bir uyarı.** Smoother her durumun sözüne olduğu gibi inanır. 500. epokta fazdaki bir sıçrama yakalanmadıysa yanlış ambiguity önceki bütün epoklara yayılır. Ayrıca komşu epokların smoothing
sonuçları güçlü biçimde korelasyonludur: Hepsi aynı hatayla kaymış olsa bile saçılmaları küçüktür.

## 5.15 Sık yapılan hatalar

* **Süreç gürültüsünü epok başına vermek.** O zaman sonuç örnekleme aralığına bağlı olur. $\mathrm m/\sqrt{\mathrm s}$ birimini kullanın ve varyansı $\Delta t$ ile çarpın.
* **Varyansa $q^2\Delta t$ yerine $(q \Delta t)^2$ eklemek** ya da $q$ ile $q^2$ değerini karıştırmak.
* **Bir durum yeniden başlatılırken kovaryansları unutmak.** Yalnızca köşegen elemanı değiştirilirse eski korelasyonlar öteki durumları çeker.
* **Uzun bir filtre çözümünün hesaplanan standart sapmalarını olduğu gibi kabul etmek.** Kodun hataları dakikalarca sürer. Saatler sonra filtre ambiguity'leri milimetresine kadar bildiğini sanır, oysa bu doğru
  değildir (4.8 kısmı).
* **İki kez smoothing uygulamak**, yani smoothing uygulanmış konumları bağımsız ölçülermiş gibi başka bir filtreye vermek.
* **Güvenlik olsun diye bir sabite "küçük" bir süreç gürültüsü vermek.** O zaman artık sabit değildir; gürültüsü $1\ \mathrm{mm}/\sqrt{\mathrm s}$ olan bir ambiguity bir saatte 6 cm kayabilir.

## Özet

* Durum $\mathbf x_k=\boldsymbol\Phi_k\mathbf x_{k-1}+\mathbf w_k$ ile devam eder. Öngörü: $\hat{\mathbf x}^-_k=\boldsymbol\Phi_k\hat{\mathbf x}_{k-1}$, $\mathbf Q_k^-=\boldsymbol\Phi_k\mathbf Q_{k-1}\boldsymbol\Phi_k^\top+\mathbf S_k$.
* Güncelleme: $\mathbf K=\mathbf Q^-\mathbf A^\top(\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R)^{-1}$ ile $\hat{\mathbf x}=\hat{\mathbf x}^-+\mathbf K(\mathbf y-\mathbf A\hat{\mathbf x}^-)$ ve
  $\mathbf Q=(\mathbf I-\mathbf K\mathbf A)\mathbf Q^-$. Bu, öngörü ile ölçünün ağırlıklı ortalaması ve aynı zamanda en küçük varyanslı düzeltmedir.
* Random walk: $S=q^2\Delta t$, $q$ birimi $\mathrm m/\sqrt{\mathrm s}$. Gauss-Markov süreci: $\varphi=e^{-\Delta t/\tau}$, $S=(1-\varphi^2)\sigma^2$.
* Beyaz gürültü durumları her epokta yeniden başlatılır: yaklaşık değer, büyük varyans, sıfır kovaryans. Bu, pratikte onları epok epok elimine etmekle aynıdır.
* Innovation'ların kovaryansı $\mathbf D=\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R$ olur ve model doğruysa innovation'lar zaman içinde korelasyonsuzdur.
* Çok az süreç gürültüsü, standart sapmaların göstermediği bir geride kalmaya yol açar; çok fazlası doğruluğu harcar.
* Smoother (5.30) sonraki bilgiyi geriye taşır. Bilgiyi yalnızca taşınan durumlar aktarır ve korelasyonlar sayesinde bir epokun bütün durumları bundan yararlanır.
* Filtre ile smoother, bütün epokların tek ve büyük bir dengelemesiyle aynı sonucu verir.

## Alıştırmalar

**5.1** Bir termometre $\sigma=0.5$ °C ile 20.0 °C gösteriyor. Siz $\sigma=1$ °C ile 18 °C olduğunu düşünüyordunuz. Kazancı, yeni kestirimi ve varyansı hesaplayın. Bir saat sonra sıcaklık 1 °C
(standart sapma) değişmiş olabilir ve 21 °C okuyorsunuz. Hesabı sürdürün.

**5.2** Zenit ıslak gecikmesi, $q=10^{-4}\ \mathrm m/\sqrt{\mathrm s}$ olan bir random walk'tur. 5 min, 3 h ve 12 h içindeki değişiminin standart sapması ne kadardır? Veri 30 s'den 5 min'e
seyreltiliyor. Hangi $q$ değeri kullanılmalıdır?

**5.3** (5.8) formülünün (5.9) formülünün özel bir durumu olduğunu gösterin: (5.7) kazancını Joseph biçiminde yerine koyun.

**5.4** Bir Gauss-Markov sürecinde $\sigma=10$ cm ve $\tau=10$ min. Sinyal kesildiğinde değer 1 cm'ye kadar biliniyordu. 1, 10 ve 60 min sonra standart sapması ne kadardır? Kısa sürelerde aynı davranan random
walk ile karşılaştırın.

**5.5** Tamamen sabit bir durumda, bütün epokların smoothing kestiriminin son filtrelenmiş kestirim olduğunu (5.30) ile gösterin. Bu, statik bir konuma smoothing uygulamak için ne anlama gelir?

**5.6** Durum, konum ve hızdan oluşuyor. Hız her kısa $d\tau$ süresinde, varyansı $q_a^2 d\tau$ olan bağımsız ve rastgele bir değişim alıyor. $\Delta t$ aralığındaki süreç gürültüsünün şu olduğunu
gösterin:

```math
\mathbf S=q_a^2\begin{pmatrix}\Delta t^3/3&\Delta t^2/2\\\Delta t^2/2&\Delta t\end{pmatrix} .
```

$q_a$ büyüklüğünün birimi nedir?

**5.7** (Bilgisayar) 5.10 kısmındaki örneği alın ve filtreye haber vermeden 60. epokta fazı 0.2 m sıçratın. Filtrelenmiş ve smoothing uygulanmış koordinatın hatalarını sıçramadan önce ve sonra
karşılaştırın. Sonra ambiguity'yi bu epokta yeniden başlatın ve ikisini de yineleyin. Smoother şimdi 1 ile 59 arasındaki epoklar hakkında ne biliyor?

**5.8** (Bilgisayar) Bir epok içindeki bağımsız ölçülerin *sırasının* önemli olmadığını gösterin: Her epokun kodunu ve fazını, ikisiyle tek güncelleme yapmak yerine, art arda iki güncellemeyle işleyin. O
zaman hangi işlem çok kolaylaşır?

## Nerede kullanılıyor

* `positioning/ppp.py`: (5.4), (5.5), (5.7) ve (5.8) ile genişletilmiş Kalman filtresi; her güncellemeden sonra matris simetrik yapılır. Sabit: statik konum ve ambiguity'ler. Random walk: zenit ıslak
  gecikmesi ($10^{-4}\ \mathrm m/\sqrt{\mathrm s}$), gradyanlar ($10^{-5}$), sistemler arası bias'lar ($10^{-3}$) ve istenirse kinematik konum. Yeniden başlatılan: alıcı saati, kinematik konum, yeni ambiguity'ler
  (`_reset`); standart sapmaları 100, 100 ve 60 m'dir.
* `positioning/ppp_uc.py`: bunlara ek olarak random walk biçiminde iyonosfer gecikmeleri ($2\times10^{-2}\ \mathrm m/\sqrt{\mathrm s}$); tek frekansta ise iyonosfer haritasının çevresinde, korelasyon süresi
  bir saat olan bir Gauss-Markov süreci, (5.17). Bu hesap motorunda smoother yoktur.
* `positioning/relative.py`: iki alıcı arasındaki iyonosfer gecikmeleri, $\tau=300$ s olan bir Gauss-Markov süreci olarak; $\sigma$ değeri bazın o andaki uzunluğunu izler.
* `ppp.py` içindeki `_rts_smooth` (`relative.py` de kullanır): yalnızca taşınan durumlarla (5.33), durumların söndüğü yerde $\varphi$ çarpanlarıyla. Varsayılan olarak kinematik PPP'de, kinematik bazlarda ise istenirse
  çalışır; 2 GB'den fazla bellek gerekecekse atlanır.
* Güncellemeden sonra test edilen, innovation'lar değil residual'lardır ([14. bölüm](14-data-quality.md)).
* Tam sayılar filtrelenmiş ya da smoothing uygulanmış durumdan çözülür ve hiçbir zaman filtreye geri verilmez ([17. bölüm](17-integer-ambiguities.md)).

## Okuma önerileri

* [Kalman (1960)][kalman-1960], filtre üzerine özgün makale.
* [Rauch vd. (1965)][rauch-1965], smoother üzerine özgün makale.
* [Koch (1999)][koch-1999], doğrusal modellerde kestirim; en küçük karelerle ilişkisi için.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017], filtrenin GNSS'te kullanımını içeren el kitabı.

[kalman-1960]: appendix-e-bibliography.md#kalman-1960
[koch-1999]: appendix-e-bibliography.md#koch-1999
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[rauch-1965]: appendix-e-bibliography.md#rauch-1965
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
