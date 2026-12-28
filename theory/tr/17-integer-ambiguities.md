# 17. Tam sayı ambiguity'ler

Bir taşıyıcı dalganın fazı birkaç milimetreye kadar okunabilir, ama alıcı uydu ile kendisi arasında kaç tam dalga bulunduğunu bilmez. Bu sayı bir tam sayıdır. Şimdiye kadar ona herhangi bir gerçel bilinmeyen gibi davrandık. Bu bölüm üç
soruyu yanıtlıyor: sayının tam sayı olduğunu kullanmak neden bu kadar değerlidir, doğru tam sayıyı nasıl buluruz ve bulduğumuzun *gerçekten* doğru olduğundan ne kadar emin olabiliriz? Bunun için en küçük kareleri ve kovaryans matrislerini ([4. bölüm](04-least-squares.md)), ayrıca gözlem denklemlerini
([8. bölüm](08-observation-equations.md)) bilmeniz gerekir. Bu bölümün yöntemlerini sonraki bölümlerin hepsi kullanır: bazlar
([18. bölüm](18-baselines.md)), PPP ([19. bölüm](19-ppp-ar.md)), GLONASS ([20. bölüm](20-glonass.md)) ve ağ RTK'sı
([21. bölüm](21-network-rtk.md)).

## 17.1 Bir tam sayı ne kazandırır?

Metre rakamları silinmiş bir katlanır metre düşünün. Milimetre çizgileri kusursuz. Üzerinde "bilmem kaç metre 437 mm" okuyorsunuz. Bir
arkadaşınız uzunluğu göz kararı kestiriyor: yaklaşık 6.5 m, ama en iyi ihtimalle 0.2 m doğrulukla. İkiniz birlikte uzunluğu milimetresine kadar bilirsiniz, çünkü 437 mm ile biten ve bu kestirimle
uyuşan tek değer 6.437 m'dir. Yalnızca 0.8 m doğrulukla kestiren üçüncü bir kişinin yardımı olmaz: 5.437 m, 6.437 m ve 7.437 m'nin hepsi mümkün olurdu.

Kod ölçüsü göz kararı kestirimdir. Faz ölçüsü ise katlanır metredir. Çizgileri her dalga boyunda yinelenir; bu, GPS L1'de 19 cm'dir.

**Sayılarla tek bir uzaklık.** Bir $b$ uzaklığını hem kod ile, $P=b$, hem de faz ile, $L=b+\lambda a$, ölçüyoruz. Gözlem denkleminin öteki bütün terimlerinin bilindiğini ve giderildiğini varsayalım. Standart sapmalar $\sigma_P=0.30$ m ve $\sigma_L=0.003$ m,
dalga boyu $\lambda=0.19029$ m olsun. İki ölçü ve iki bilinmeyen var; ambiguity gerçel sayı alınırsa çözüm şöyledir:

```math
\hat b = P,\qquad \hat a=\frac{L-P}{\lambda},\qquad \sigma_{\hat a}=\frac{\sqrt{\sigma_L^2+\sigma_P^2}}{\lambda}=1.58\ \text{çevrim}. \tag{17.1}
```

$\hat b=P$ eşitliğine bakın: hassas fazın hiçbir katkısı olmamıştır. Bir denklem vermiş, yanında da yeni bir bilinmeyen getirmiştir. Ölçülen değerler $P=23.41$ m ve $L=15.160$ m olsun. O zaman $\hat a=-43.35$ bulunur, belirsizliği 1.58'dir. $-41$ ile $-46$ arasındaki tam sayıların hepsi
akla yatkındır. Karar veremeyiz.

Şimdi 100 kez ölçüyoruz. Kodun ortalaması $23.163$ m, standart sapması $\sigma=0.03$ m olur (hatalar bağımsızsa; bu koşul bizi
17.10 kısmında uğraştıracak). Ambiguity $\hat a=-42.06\pm0.16$ değerini alır. Yakında yalnız bir tam sayı vardır: $\check a=-42$. Onu yerine koyuyoruz:

```math
\check b=L-\lambda\check a=15.160+42\times0.19029=23.152\ \text{m},\qquad \sigma_{\check b}\approx\sigma_L=0.003\ \text{m}.
```

Tam sayının bilindiği anda standart sapma 30 mm'den 3 mm'ye düşer. Faz artık, tek bir kod ölçüsünden yüz kat daha hassas bir uzaklıktır.

Gerçel sayı ambiguity'li çözüme **float çözüm** denir ve bir şapkayla, $\hat a$ ile gösterilir. Tam sayılı çözüm ise
**fixed çözümdür** ve ters şapkayla, $\check a$ ile gösterilir.

**Bütün bir konum.** Birbirine yakın duran iki alıcı sekiz uyduyu *tek bir epok* boyunca iki frekansta gözlüyor. Aralarındaki
mesafe o kadar küçük ki geometri ve gürültü dışında her şey yok oluyor (bunu [18. bölüm](18-baselines.md) türetir). Alıcı saatleri de yok olsun diye ilk uyduya göre
farklar alıyoruz. Bilinmeyenler üç koordinat ile $2\times7$ tam sayıdır. Aşağıdaki program tasarım matrislerini kuruyor ve bilinmeyenlerin kovaryans matrisini hesaplıyor. Bunun için ölçüye gerek yoktur
([4. bölüm](04-least-squares.md)).

```python
import numpy as np
from math import erf, sqrt

lam = 299792458.0 / np.array([1575.42e6, 1227.60e6])              # GPS L1 and L2 [m]
az = np.radians([20, 75, 130, 185, 230, 290, 330, 60])
el = np.radians([35, 62, 25, 48, 15, 70, 30, 12])
u = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)   # east, north, up
D = np.hstack([-np.ones((7, 1)), np.eye(7)])                       # differences to the first satellite


def model(lam, sigma_code=0.3, sigma_phase=0.003):
    """Design matrices of position and ambiguities, and covariance of the observations of one epoch."""
    n, nf = 7, len(lam)
    C = D @ np.diag(2.0 * (1.0 + 1.0 / u[:, 2] ** 2)) @ D.T         # two receivers, weights by elevation
    Ab = np.vstack([-D @ u] * (2 * nf))                             # code and phase see the same geometry
    Aa = np.vstack([np.zeros((nf * n, nf * n)), np.kron(np.diag(lam), np.eye(n))])
    R = np.kron(np.diag([sigma_code ** 2] * nf + [sigma_phase ** 2] * nf), C)
    return Ab, Aa, R


def covariance(Ab, Aa, R):
    """Covariance matrices of the float solution: position, position-ambiguities, ambiguities."""
    A = np.hstack([Ab, Aa])
    Q = np.linalg.inv(A.T @ np.linalg.inv(R) @ A)
    return Q[:3, :3], Q[:3, 3:], Q[3:, 3:]


Qb, Qba, Qa = covariance(*model(lam))
Qb_fixed = Qb - Qba @ np.linalg.inv(Qa) @ Qba.T                     # equation (17.10)
print("position, float [m]   east, north, up:", np.sqrt(np.diag(Qb)).round(3))
print("position, fixed [m]   east, north, up:", np.sqrt(np.diag(Qb_fixed)).round(4))
print("float ambiguities [cycles]:", np.sqrt(np.diag(Qa)).round(1))
```

```text
position, float [m]   east, north, up: [0.528 0.421 1.026]
position, fixed [m]   east, north, up: [0.0053 0.0042 0.0103]
float ambiguities [cycles]: [2.2 3.3 3.4 4.8 2.8 2.1 2.5 1.7 2.6 2.6 3.7 2.2 1.6 1.9]
```

Float çözümün konumu kodun konumudur: yatayda yarım metre, yükseklikte bir metre. Tam sayılarla bu 5 mm ve 10 mm olur, hem de tek bir epoktan. Aradaki çarpan $\sigma_P/\sigma_L=100$ kadardır; alıştırma 17.1 bunu kanıtlamanızı istiyor. Son satıra dikkat edin: her
ambiguity'nin belirsizliği tek başına iki ile beş çevrim arasındadır. Bu sayılardan 14 tam sayıyı bulmak umutsuz görünür. Değildir. Bunun nedenini görmek bu bölümün asıl konusudur.

**Zamanla.** Ölçmeye devam edersek uydular hareket eder ve float çözüm kendiliğinden iyileşir. Şekil, bir saat boyunca formal standart sapmayı gösteriyor.

![Float ve fixed konumun ölçü süresine göre standart sapması](figures/ch17-float-fixed.svg)

*Kısa bir statik bazın formal hassasiyeti: GPS'e benzeyen simüle edilmiş bir uydu sisteminin dokuz uydusu, iki frekans, 30 s'de bir ölçü. Fixed çözüm ilk epoktan başlayarak santimetre düzeyindedir. Float çözüme ise uzun dakikalar gerekir, çünkü uyduların
hareket etmesini beklemek zorundadır.*

Tam sayılar zaman kazandırır. Duran bir alıcının float çözümü uzun saatler sonra neredeyse fixed çözüm kadar iyi hale gelir ve ambiguity'leri çözmek pek bir şey katmaz. Hareketli bir alıcıda ya da dakikalar süren bir oturumda ise fark, desimetre ile santimetre arasındaki farktır.

## 17.2 Model ve üç karenin toplamı

Gözlem denklemlerini, tam sayıları öteki bilinmeyenlerden ayıran bir biçimde yazıyoruz:

```math
\mathbf y=\mathbf A_b\,\mathbf b+\mathbf A_a\,\mathbf a+\boldsymbol\varepsilon,\qquad \mathbf a\in\mathbb Z^n,\ \mathbf b\in\mathbb R^p. \tag{17.2}
```

$\mathbf a$, *çevrim cinsinden* $n$ tam sayı ambiguity'yi, $\mathbf b$ ise gerçel değerli bütün bilinmeyenleri içerir: koordinatlar, saatler, gecikmeler. (Bu
$\mathbf b$'nin kod bias'ları $b_{r,j}$ ile ilgisi yoktur.) $\mathbb Z$ tam sayılar kümesidir. $\mathbf x=(\mathbf b,\mathbf a)$ simgesi yine bütün bilinmeyenleri, $\mathbf A=(\mathbf A_b,\mathbf A_a)$ tasarım matrisinin tamamını,
$\mathbf R$ de $\mathbf y$'nin kovaryans matrisini gösterir.

En küçük kareler, şu ifadeyi en küçük yapan $\mathbf x$'i arar:

```math
F(\mathbf a,\mathbf b)=\lVert\mathbf y-\mathbf A_b\mathbf b-\mathbf A_a\mathbf a\rVert^2_{\mathbf R},\qquad \lVert\mathbf v\rVert^2_{\mathbf R}=\mathbf v^\top\mathbf R^{-1}\mathbf v . \tag{17.3}
```

Kısa $\lVert\cdot\rVert_{\mathbf R}$ yazımı, her doğrultunun kendi standart sapması cinsinden ölçüldüğü bir uzunluktur.
Tam sayılar varken bir türevi sıfıra eşitleyip geçemeyiz. Ama $F$'yi, birbiri ardına ele alınabilecek üç parçaya ayırabiliriz. Türetme iki adımdan oluşur.

**Adım 1: residual'ları ayırmak.** $\hat{\mathbf x}$, tam sayılar hiç gözetilmeden bulunan olağan en küçük kareler çözümü olsun; kovaryans matrisi $\mathbf Q=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}$, residual'ları da
$\hat{\mathbf v}=\mathbf y-\mathbf A\hat{\mathbf x}$ olur. Başka herhangi bir $\mathbf x$ için
$\mathbf y-\mathbf A\mathbf x=\hat{\mathbf v}+\mathbf A(\hat{\mathbf x}-\mathbf x)$ yazabiliriz. Normal denklemlere göre
$\mathbf A^\top\mathbf R^{-1}\hat{\mathbf v}=\mathbf 0$ olduğundan karışık terimler yok olur:

```math
\lVert\mathbf y-\mathbf A\mathbf x\rVert^2_{\mathbf R}=\lVert\hat{\mathbf v}\rVert^2_{\mathbf R}+(\hat{\mathbf x}-\mathbf x)^\top\mathbf Q^{-1}(\hat{\mathbf x}-\mathbf x). \tag{17.4}
```

Bu, Pisagor teoremidir: residual'lar, bilinmeyenlerin değiştirebileceği her şeye diktir.

**Adım 2: $\mathbf a$ ile $\mathbf b$'yi birbirinden ayırmak.** Kovaryans matrisini bloklara bölüyoruz:

```math
\mathbf Q=\begin{pmatrix}\mathbf Q_{\hat b}&\mathbf Q_{\hat b\hat a}\\ \mathbf Q_{\hat a\hat b}&\mathbf Q_{\hat a}\end{pmatrix},\qquad
\mathbf T=\begin{pmatrix}\mathbf I&-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\\ \mathbf 0&\mathbf I\end{pmatrix}. \tag{17.5}
```

$\mathbf T$ matrisi $\hat{\mathbf b}$'den, $\hat{\mathbf a}$ ile korelasyonlu olan kısmı çıkarır. Çarpımı yapınca, bunun kovaryans matrisini blok köşegen hale getirdiğini görürsünüz:

```math
\mathbf T\,\mathbf Q\,\mathbf T^\top=\begin{pmatrix}\mathbf Q_{\hat b|\hat a}&\mathbf 0\\ \mathbf 0&\mathbf Q_{\hat a}\end{pmatrix},\qquad
\mathbf Q_{\hat b|\hat a}=\mathbf Q_{\hat b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\mathbf Q_{\hat a\hat b}. \tag{17.6}
```

Bu denklemin tersini alıp $\mathbf Q^{-1}=\mathbf T^\top(\mathbf T\mathbf Q\mathbf T^\top)^{-1}\mathbf T$ eşitliğini elde ediyoruz. O zaman (17.4)'teki karesel form
için yalnız $\mathbf T(\hat{\mathbf x}-\mathbf x)$ vektörü gerekir. Bu vektörün alt parçası $\hat{\mathbf a}-\mathbf a$ olur. Üst parçası
$\hat{\mathbf b}-\mathbf b-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a)$ ifadesidir; bunu
$\hat{\mathbf b}(\mathbf a)-\mathbf b$ biçiminde yazıyoruz. Buradaki kısaltma şudur:

```math
\hat{\mathbf b}(\mathbf a)=\hat{\mathbf b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a). \tag{17.7}
```

Sonuç, bütün teorinin dayandığı **üç kareye ayrıştırmadır** ([Teunissen, 1995][teunissen-1995]):

```math
F(\mathbf a,\mathbf b)=\underbrace{\lVert\hat{\mathbf v}\rVert^2_{\mathbf R}}_{\text{residual'lar}}
+\underbrace{\lVert\hat{\mathbf a}-\mathbf a\rVert^2_{\mathbf Q_{\hat a}}}_{\text{ambiguity'ler}}
+\underbrace{\lVert\hat{\mathbf b}(\mathbf a)-\mathbf b\rVert^2_{\mathbf Q_{\hat b|\hat a}}}_{\text{geri kalanı}} . \tag{17.8}
```

Şimdi minimumu bulmak kolaydır. Birinci parça bilinmeyenlere bağlı değildir. Üçüncü parça her zaman sıfır yapılabilir: $\mathbf a$ ne olursa olsun
$\mathbf b=\hat{\mathbf b}(\mathbf a)$ seçeriz. Demek ki tam sayıların yalnız ikinci parçayı en küçük yapması gerekir ve bunun için artık ölçülere ihtiyaç yoktur. Buradan üç adımlık bir tarif çıkar.

1. **Float çözüm.** Olağan en küçük kareler veya bir filtre $\hat{\mathbf a}$, $\hat{\mathbf b}$ ve $\mathbf Q$'yu verir.
2. **Tam sayı kestirimi.** $\mathbf Q_{\hat a}$ metriğinde $\hat{\mathbf a}$'ya en yakın tam sayı vektörü bulunur:

```math
\check{\mathbf a}=\arg\min_{\mathbf z\in\mathbb Z^n}\ (\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z). \tag{17.9}
```

3. **Fixed çözüm.** Öteki bilinmeyenler (17.7) ile düzeltilir:

```math
\check{\mathbf b}=\hat{\mathbf b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a}),\qquad
\mathbf Q_{\check b}=\mathbf Q_{\hat b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\mathbf Q_{\hat a\hat b}. \tag{17.10}
```

Kovaryans matrisi (17.6)'dan çıkar: bu denklem, sabit bir $\mathbf a$ ile $\hat{\mathbf b}(\mathbf a)$'nın $\hat{\mathbf a}$ ile korelasyonsuz olduğunu gösterir. Her zaman bir şey çıkarıldığı için fixed çözüm hiçbir zaman float çözümden daha az hassas değildir. Ancak
kolayca unutulan bir koşul var: $\check{\mathbf a}$'ya *bilinen bir sabit* gibi davranılır. Buna ancak tam sayılar pratikte kesin olarak doğruysa izin vardır.

**Aynısı filtre diliyle.** (17.10) denklemi, Kalman filtresinin ([5. bölüm](05-kalman-filter.md)) "$\mathbf a$, $\check{\mathbf a}$'ya eşittir" sanal ölçüsüyle ve sıfır gürültüyle yapılan ölçü güncellemesidir. Durum $\mathbf x$, kovaryansı
$\mathbf Q$ ise ve durumun bazı $\mathbf C\mathbf x$ birleşimlerinin tam sayılarını biliyorsak, yani $\mathbf C\mathbf x=\mathbf c$ ise, şunlar geçerlidir:

```math
\check{\mathbf x}=\hat{\mathbf x}-\mathbf K(\mathbf C\hat{\mathbf x}-\mathbf c),\qquad \mathbf K=\mathbf Q\mathbf C^\top(\mathbf C\mathbf Q\mathbf C^\top)^{-1},\qquad \check{\mathbf Q}=\mathbf Q-\mathbf K\mathbf C\mathbf Q. \tag{17.11}
```

Bu biçim kullanışlıdır: durumu yeniden sıralamak gerekmez; ambiguity farklarıyla ve başka her türlü birleşimle de çalışır.

## 17.3 Tam sayıları seçmenin üç yolu

Her gerçel vektöre bir tam sayı vektörü atayan her kural bir tam sayı kestiricisidir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 23. bölüm). Bunlardan üçüne, kalite sırasına göre bakıyoruz.

### Yuvarlama

$\hat{\mathbf a}$'nın her bileşeni en yakın tam sayıya yuvarlanır. Bu hızlıdır, ama korelasyonları tümüyle göz ardı eder.

### Bootstrapping: sırayla yuvarlama

Bootstrapping korelasyonu basit bir yolla kullanır. *Bir* ambiguity'yi yuvarlayın. Bu tam sayı doğruysa artık bir bilinmeyen tam olarak bellidir ve ötekilerin hepsi (17.7) ile iyileştirilebilir. Sonra bir sonrakini yuvarlayın, kalanları iyileştirin ve böyle devam edin.

Yapıyı görmek için kovaryans matrisini şu çarpanlara ayırıyoruz:

```math
\mathbf Q_{\hat a}=\mathbf L^\top\mathbf D\,\mathbf L, \tag{17.12}
```

Burada $\mathbf L$, köşegeninde birler bulunan bir alt üçgen matristir; $\mathbf D$ ise elemanları $d_1,\dots,d_n$ olan köşegen matristir. İki ambiguity için aşağıdaki sonucu çarparak kontrol edebilirsiniz:

```math
\mathbf L=\begin{pmatrix}1&0\\ \ell&1\end{pmatrix},\qquad \ell=\frac{q_{12}}{q_{22}},\qquad d_2=q_{22},\qquad d_1=q_{11}-\frac{q_{12}^2}{q_{22}}. \tag{17.13}
```

$n$ ambiguity için aynı adım sonuncudan birinciye doğru yinelenir.

$d_i$ ve $\ell_{ij}$ ne anlama gelir? $\mathbf w$ vektörünü $\hat{\mathbf a}-\mathbf a=\mathbf L^\top\mathbf w$ ile tanımlayalım. Varyansların yayılmasına göre
$\mathbf w$'nin kovaryans matrisi $\mathbf L^{-\top}\mathbf Q_{\hat a}\mathbf L^{-1}=\mathbf D$ olur. Demek ki bileşenleri korelasyonsuzdur. Alttan başlayıp satır satır yazarsak:

```math
\begin{aligned}
\hat a_n-a_n&=w_n,\\
\hat a_{n-1}-a_{n-1}&=w_{n-1}+\ell_{n,n-1}\,w_n,\\
\hat a_i-a_i&=w_i+\sum_{j>i}\ell_{ji}\,w_j .
\end{aligned} \tag{17.14}
```

Son satır şunu söyler: $i$ numaralı ambiguity'nin hatası, yeni bir $w_i$ parçasıyla, sonraki ambiguity'lerin hataları bilinir bilinmez belli olan bir parçadan oluşur. Sonraki tam sayıları biliyorsak ikinci parçayı çıkarabiliriz. Geriye **koşullu kestirim** kalır:

```math
\hat a_{i|I}=\hat a_i-\sum_{j>i}\ell_{ji}\,(\hat a_{j|J}-\check a_j), \tag{17.15}
```

Burada $I$, "$i$'den sonraki bütün ambiguity'ler verilmişken" demektir. Bu kestirimin hatası $w_i$, varyansı $d_i$'dir. Demek ki *$\mathbf D$'nin köşegen elemanları koşullu varyanslardır*. Bootstrapping (17.15)'i $i=n,n-1,\dots,1$ için hesaplar ve her seferinde yuvarlar:
$\check a_i=\mathrm{round}(\hat a_{i|I})$.

### Tam sayı en küçük kareler

Bootstrapping ambiguity'lere birbiri ardına karar verir ve hiç geriye bakmaz. (17.9) kestiricisi ise hepsine birlikte bakar. Buna
**tam sayı en küçük kareler** (integer least squares, ILS) denir. Çözümünün bir formülü yoktur; aramak gerekir. Çarpanlara ayırma burada da işe yarar. (17.14) ile karesel form, bağımsız terimlerin toplamına dönüşür:

```math
(\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)=\sum_{i=1}^n\frac{(\hat a_{i|I}-z_i)^2}{d_i}, \tag{17.16}
```

Buradaki koşullu kestirimler artık denenen $z_j$ değerlerine göre koşulludur. Bootstrapping, sonuncudan başlayarak terimleri birer birer küçültür. Tam sayı en küçük kareler ise *toplamı* küçültür. Sonraki terimler daha küçük olsun diye şimdi daha büyük bir terimi kabul edebilir.

## 17.4 Pull-in region'lar

İki ambiguity varken üç kuralı çizebiliriz. Aynı $\mathbf z$ tam sayı vektörüne atanan bütün float vektörler, $\mathbf z$'nin **pull-in region**'ını (çekim bölgesini) oluşturur. Aklı başında her kuralda üç şey ortaktır: bölgeler düzlemi boşluk bırakmadan doldurur,
üst üste binmez ve birbirinin tam sayılar kadar kaydırılmış kopyalarıdır ([Teunissen, 1999][teunissen-1999]).

* **Yuvarlama:** her $i$ için $|\hat a_i-z_i|\le\frac12$. Bölgeler birim karelerdir.
* **Bootstrapping:** $|\hat a_{i|I}-z_i|\le\frac12$. İkinci ambiguity'nin sınırları sabittir, birincininkiler $\ell(\hat a_2-z_2)$ kadar kayar. Bölgeler paralelkenardır.
* **Tam sayı en küçük kareler:** $\hat{\mathbf a}$, $\mathbf z$'ye başka her $\mathbf z+\mathbf n$ tam sayı vektöründen daha yakınsa $\mathbf z$'ye aittir. İki uzaklığın karesini karşılaştırınca $\hat{\mathbf a}-\mathbf z$'nin kareli terimleri birbirini götürür ve şu kalır:

```math
\left|\mathbf n^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)\right|\le\tfrac12\,\mathbf n^\top\mathbf Q_{\hat a}^{-1}\mathbf n\qquad\text{bütün tam sayı vektörleri: }\mathbf n\neq\mathbf 0. \tag{17.17}
```

Her $\mathbf n$, iki paralel doğruyla sınırlanan bir şerit verir. Düzlemde üç şerit yeter; dolayısıyla bölgeler altıgendir (korelasyon yoksa karedir).

![Yuvarlama, bootstrapping ve tam sayı en küçük karelerin pull-in region'ları, simüle edilmiş float ambiguity'lerle](figures/ch17-pull-in-regions.svg)

*Gerçek değerleri sıfır olan iki korelasyonlu ambiguity'nin simüle edilmiş float çözümleri. Mavi: kural doğru tam sayıları veriyor. Kırmızı: vermiyor. Gölgeli üç bölgenin de alanı 1'dir. Bulutun biçimine en iyi altıgen uyar.*

Bölgelerin hepsinin alanı aynıdır, bir çevrim karedir, çünkü her tam sayı vektörü için bir bölge vardır. Bir kestirici, bölgesi float çözümün en olası olduğu yerleri kapsıyorsa iyidir. Şekil, biçimin önemli olduğunu ve tam sayı en küçük karelerin kazandığını gösteriyor. Bu,
örneğe özgü bir rastlantı değildir. [Teunissen (1999)][teunissen-1999], bu türden başka hiçbir kestiricinin doğru sonucu verme olasılığının bundan yüksek olmadığını kanıtlamıştır. Kanıtın ana düşüncesi birkaç satıra sığar. $f(\mathbf a)$, $\hat{\mathbf a}-\mathbf a$ hatasının olasılık yoğunluğu olsun. Uzayı
birim hücrelere bölüyoruz. Hata sıfırın bölgesine düşerse kestirim doğrudur. Bu bölge, hücrelerin tam sayılar kadar kaydırılmış parçalarından oluştuğu için olasılık şöyledir:

```math
P(\check{\mathbf a}=\mathbf a)=\int_{\text{birim hücre}}f(\mathbf e-\mathbf z(\mathbf e))\,d\mathbf e ,
```

Burada $\mathbf z(\mathbf e)$, kuralın hücredeki $\mathbf e$ noktasında seçtiği kaydırmadır. Her noktada bir kaydırma seçebiliriz. İntegral, her yerde $f$'nin en büyük olduğu kaydırmayı seçersek en büyük olur. Normal dağılımda $f$'nin büyük olduğu yer, (17.9) karesel formunun
küçük olduğu yerdir. Bu da tam sayı en küçük karelerdir.

## 17.5 Korelasyon yuvarlamayı neden başarısız kılar?

İlk örnekteki 14 ambiguity'nin standart sapmaları iki ile beş çevrim arasındaydı. Bunları yuvarlamak piyangodur. Bu belirsizlik nereden gelir? Fazlardan değil. Konumdan gelir: konum bir metre oynarsa *bütün* ambiguity'ler birlikte değişir; bu geometride
dokuz çevrime kadar (bunlar iki uydu arasındaki farklara aittir ve bir metre, L1'in 5.3 dalga boyudur). Yalnız üç koordinat var, ambiguity ise 14 tane. Demek ki 14 belirsiz sayının içinde yalnız üç belirsiz büyüklük vardır. $n$ boyutlu uzayda olası float çözümlerin bulutu bir küre değil, üç doğrultuda çok uzun, ötekilerin
hepsinde çok ince bir elipsoittir. Düzlemde iğneye benzer.

En basit durumda bir uzaklık ve iki frekans vardır. Kod uzaklığı $\sigma_P$ ile verir. O zaman:

```math
\hat a_1=\frac{L_1-\hat b}{\lambda_1},\quad \hat a_2=\frac{L_2-\hat b}{\lambda_2},\qquad
\mathbf Q_{\hat a}=\sigma_P^2\begin{pmatrix}\lambda_1^{-2}&\lambda_1^{-1}\lambda_2^{-1}\\ \lambda_1^{-1}\lambda_2^{-1}&\lambda_2^{-2}\end{pmatrix}+\sigma_L^2\begin{pmatrix}\lambda_1^{-2}&0\\0&\lambda_2^{-2}\end{pmatrix}. \tag{17.18}
```

$\sigma_P=0.3$ m ve $\sigma_L=0.003$ m için standart sapmalar 1.58 ve 1.23 çevrim, korelasyon ise 0.9999 olur. Şimdi iki ambiguity'nin *farkına* bakın. $\hat b$'nin hatası bu farka yalnız $1/\lambda_1-1/\lambda_2$ çarpanıyla, yani metre başına 5.26 yerine 1.16 çevrimle
girer. İkisinden hiçbiri bir çevrimden daha iyi bilinmediği halde farkın standart sapması 0.35 çevrimdir. Bu kombinasyonu
[8. bölümden](08-observation-equations.md) tanıyorsunuz: dalga boyu 86 cm olan wide-lane, $N_1-N_2$.

İşin anahtarı budur. İki tam sayının farkı da tam sayıdır. Özgün ambiguity'leri yuvarlamak zorsa, yuvarlaması daha kolay olan ve aynı bilgiyi taşıyan *kombinasyonlar* ararız. Wide-lane, insanların dalga boyları üzerine düşünerek bulduğu böyle bir kombinasyondur.
Bir sonraki kısımdaki yöntem ise en iyilerini, uydu ve frekans sayısı ne olursa olsun, hesapla bulur.

## 17.6 Z-dönüşümü

### Hangi dönüşümlere izin vardır?

Yeni ambiguity'lere geçiyoruz ([Teunissen, 1995][teunissen-1995]):

```math
\mathbf z=\mathbf Z^\top\mathbf a,\qquad \hat{\mathbf z}=\mathbf Z^\top\hat{\mathbf a},\qquad \mathbf Q_{\hat z}=\mathbf Z^\top\mathbf Q_{\hat a}\mathbf Z. \tag{17.19}
```

Dönüşüm iki yönde de çalışmalıdır: tam sayılar tam sayılara dönüşmeli ve her $\mathbf z$ tam sayı vektörü bir $\mathbf a$ tam sayı vektöründen gelmelidir. Bu yüzden $\mathbf Z$ ve $\mathbf Z^{-1}$'in ikisinin de elemanları tam sayı olmalıdır. Tam sayılı bir matrisin determinantı
tam sayıdır ve $\det\mathbf Z\cdot\det\mathbf Z^{-1}=1$ olur. Buradan $\det\mathbf Z=\pm1$ çıkar. Bunun tersi de doğrudur, çünkü Cramer kuralı ters matrisi, tam sayı olan alt determinantların matrisinin $\pm1$ olan determinanta bölümü olarak verir. Böyle matrislere *unimodüler* denir.

Örnek: $(N_1-N_2, N_2)$ dönüşümüne izin vardır, determinantı 1'dir. $(N_1-N_2, N_1+N_2)$ çiftine izin yoktur, determinantı 2'dir. Bu iki sayı her zaman ya ikisi birden çift ya da ikisi birden tek olurdu. Bunu göz ardı eden bir kestirici $(1,0)$ sonucunu verebilir; oysa buna karşılık gelen bir $N_1$ tam sayısı yoktur.

Bundan hemen iki özellik çıkar. En küçük kareler normu değişmez,
$(\hat{\mathbf z}-\mathbf z)^\top\mathbf Q_{\hat z}^{-1}(\hat{\mathbf z}-\mathbf z)=(\hat{\mathbf a}-\mathbf a)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a)$;
dolayısıyla ILS çözümü iki uzayda da aynıdır. Ayrıca $\det\mathbf Q_{\hat z}=\det\mathbf Q_{\hat a}$ olur: elipsoidin hacmi aynı kalır, yalnız biçimi değişir. Biz onu olabildiğince yuvarlak yapmak istiyoruz.

İhtiyacımız olan her unimodüler matris iki temel adımdan kurulabilir.

**Tam sayılı Gauss dönüşümü.** Bir ambiguity'den ötekinin tam sayı katını çıkarın: $a_i\leftarrow a_i-\mu a_j$. En iyi $\mu$, $\mathbf L$'nin $\ell_{ji}$ elemanı olurdu; bu, korelasyonu tümüyle giderirdi. Ama çarpan tam sayı olmak zorundadır, bu yüzden
$\mu=\mathrm{round}(\ell_{ji})$ alırız. Bundan sonra $|\ell_{ji}|\le\frac12$ olur. Koşullu varyanslar $d_i$ değişmez, çünkü çıkarılan ambiguity zaten bilinmektedir.

**Yer değiştirme (permütasyon).** İki komşunun yerini, yani sabitlenme sırasını değiştirin. $(i,i+1)$ çiftinin koşullu varyansları $d_1,d_2$, ilgili elemanı da $\ell$ olsun. (17.13)'e göre birincinin, ikincisi *sabitlenmeden* önceki varyansı şudur:

```math
d_2'=d_1+\ell^2d_2. \tag{17.20}
```

Yer değiştirmeden sonra önce bu ambiguity sabitlenir; dolayısıyla $d_2'$ onun yeni koşullu varyansıdır. $d_1d_2$ determinantı değişmez, matrisin köşegen dışı elemanı da yine $\ell d_2$ olarak kalır. Buradan şunlar çıkar:

```math
d_1'=\frac{d_1d_2}{d_2'},\qquad \ell'=\frac{\ell\,d_2}{d_2'} . \tag{17.21}
```

Yer değiştirme $d_2'<d_2$ ise yararlıdır: o zaman önce sabitlenen ambiguity daha hassas olur ve iki varyans birbirine yaklaşır. Yer değiştirme genellikle yeni bir Gauss dönüşümünün de yolunu açar, çünkü $d_2'$ küçükse $\ell'$ büyüktür.

### Elle hesaplanan bir örnek

Şu iki ambiguity'yi alalım:

```math
\hat{\mathbf a}=\begin{pmatrix}5.72\\3.56\end{pmatrix},\qquad \mathbf Q_{\hat a}=\begin{pmatrix}0.173&0.130\\0.130&0.100\end{pmatrix}.
```

Standart sapmaları 0.42 ve 0.32 çevrim, korelasyonları 0.99'dur. Yuvarlama $(6,4)$ verir.

(17.13) ile *çarpanlara ayırma*: $\ell=0.130/0.100=1.3$, $d_2=0.100$, $d_1=0.173-0.130^2/0.100=0.004$. İkinci ambiguity bilinince birincisi son derece iyi bilinir. İkincinin başlangıcı ise kötüdür: $\sqrt{0.1}=0.32$ çevrim.

*Bootstrapping:* $\check a_2=\mathrm{round}(3.56)=4$. Sonra $\hat a_{1|2}=5.72-1.3(3.56-4)=6.292$, dolayısıyla $\check a_1=6$. Sonuç yine $(6,4)$ olur.

*Adım 1, Gauss:* $\mu=\mathrm{round}(1.3)=1$. Yeni çift $(a_1-a_2, a_2)$ olur ve $\ell=0.3$ değerini alır.

*Adım 2, yer değiştirme?* $d_2'=0.004+0.3^2\times0.100=0.013$. Bu $0.100$'den küçüktür, yani evet. Sıra artık $(a_2, a_1-a_2)$ olur; (17.21) de $d_1'=0.004\times0.100/0.013=0.0308$ ve $\ell'=0.3\times0.100/0.013=2.308$ verir.

*Adım 3, Gauss:* $\mu=\mathrm{round}(2.308)=2$. Yeni birinci ambiguity $a_2-2(a_1-a_2)=-2a_1+3a_2$ olur ve $\ell=0.308$ değerini alır.

*Adım 4, yer değiştirme?* $0.0308+0.308^2\times0.013=0.032$ değeri $0.013$'ten büyüktür. Hayır. İşlem bitti:

```math
\mathbf Z^\top=\begin{pmatrix}-2&3\\1&-1\end{pmatrix},\qquad \hat{\mathbf z}=\begin{pmatrix}-0.76\\2.16\end{pmatrix},\qquad \mathbf Q_{\hat z}=\begin{pmatrix}0.032&0.004\\0.004&0.013\end{pmatrix}.
```

Korelasyon 0.99'dan 0.20'ye, standart sapmalar 0.18 ve 0.11 çevrime düştü. Artık hem yuvarlama hem bootstrapping $\check{\mathbf z}=(-1,2)$ veriyor. Geri dönüştürüyoruz: $a_1-a_2=2$ ve $-2a_1+3a_2=-1$ denklemlerinden $a_2=3$ ve $a_1=5$ çıkar. Yanıt $(5,3)$'tür, $(6,4)$ değil.

Hangisi daha iyi? (17.16) formülü $(5,3)$ için $0.56^2/0.1+(5.72-1.3\times0.56-5)^2/0.004=3.14+0.02=3.15$ verir. $(6,4)$ için ise
$0.44^2/0.1+0.292^2/0.004=1.94+21.32=23.25$ bulunur. Kâğıt üzerinde en yakın olan grid noktası, kovaryans matrisinin metriğinde en yakın olan nokta değildir.

![Örnekteki elips, Z-dönüşümünden önce ve sonra](figures/ch17-decorrelation.svg)

*Elle hesaplanan örnek. Çarpı işareti float çözümdür, elips ise kovaryans matrisinin metriğinde eşit uzaklık çizgisidir. Solda: özgün ambiguity'ler. Kırmızı kare kâğıt üzerinde daha yakındır, ama metrikte yeşil nokta çok daha yakındır. Sağda: dönüşümden sonra
aynı iki aday neredeyse yuvarlak bir elipste görülüyor ve yuvarlama doğru olanı veriyor.*

### Genel algoritma

$n$ ambiguity için bu iki adım, hiçbir yer değiştirme artık yarar sağlamayana kadar komşu çiftlere uygulanır.

```text
factorise Q = L' D L;  Z = identity;  j = n - 1
while j >= 1:
    for i = j+1 ... n:  subtract round(L[i,j]) times ambiguity i from ambiguity j   (update L and Z)
    d_new = d[j] + L[j+1,j]^2 * d[j+1]
    if d_new < d[j+1]:
        exchange the ambiguities j and j+1   (update L, D and Z);   j = min(j+1, n-1)
    else:
        j = j - 1
```

Döngü sona erer, çünkü her yer değiştirme daha önce sabitlenen ambiguity'nin koşullu varyansını sonlu bir miktar azaltır. Sonuç **dekorele edilmiş** (decorrelated) kümedir. Bu yöntem *least-squares ambiguity decorrelation adjustment*, yani LAMBDA'dır ([Teunissen, 1995][teunissen-1995]). Büyük $n$ değerlerinde
hesap süresini işlemlerin sırası belirler. [Chang vd. (2005)][chang-2005] yaygın olarak kullanılan daha hızlı bir biçimini, MLAMBDA'yı yayımlamıştır.

Bu yöntem ilk örneğimizdeki 14 ambiguity'ye ne yapar? Koşullu standart sapmaları özgün sıralamada 0.04, 0.07, 0.05, ... ve son üçü için 1.5, 1.5 ve 1.9 çevrimdir. İğne budur: konumun üç koordinatı olduğu için üç doğrultu serbesttir ve bu üçü bilinir bilinmez ötekilerin hepsi
belli olur. Dönüşümden sonra 14 değerin hepsi 0.13 ile 0.16 çevrim arasındadır. Üç kötü ambiguity'nin belirsizliği hepsine eşit olarak dağıtılmıştır.

## 17.7 Arama

Dekorelasyondan sonra bootstrapping çözümü genellikle zaten en iyisidir. "Genellikle" yetmez; üstelik doğrulama için *ikinci* en iyiye de ihtiyacımız var. Bu yüzden şu elipsoidin içindeki bütün tam sayı vektörlerini tarıyoruz ([de Jonge ve Tiberius, 1996][de-jonge-tiberius-1996]):

```math
\sum_{i=1}^n\frac{(\hat a_{i|I}-z_i)^2}{d_i}\le\chi^2 . \tag{17.22}
```

Terimlerin hepsi pozitiftir. Tam sayıları sonuncudan birinciye doğru seçersek, $\chi^2$'yi daha şimdiden aşan bir kısmi toplam hiçbir zaman geçerli bir vektöre götüremez. Bu dalı bütün devamlarıyla birlikte bırakabiliriz. $k$ düzeyi için bu şu demektir:

```math
(\hat a_{k|K}-z_k)^2\le d_k\left(\chi^2-\sum_{i>k}\frac{(\hat a_{i|I}-z_i)^2}{d_i}\right), \tag{17.23}
```

Bu, koşullu kestirimin çevresinde bir aralıktır. Arama bir ağaçta dolaşmaya benzer. Bir tam sayı seçerek bir düzey aşağı iner, aralık tükenince yukarı döner. Onu hızlandıran iki düşünce vardır ([Chang vd., 2005][chang-2005]).

* **Önce en yakın.** Her düzeyde tam sayıları koşullu kestirime uzaklıkları sırasıyla deneriz: 3.3 için bu 3, 4, 2, 5, 1, ... biçiminde bir zikzaktır. O zaman ilk tamamlanan vektör bootstrapping çözümüdür. Ayrıca bir tam sayı aralığın dışındaysa sonrakilerin hepsi de dışındadır.
* **Daraltma.** Sonsuz bir $\chi^2$ ile başlarız. İstediğimiz sayıda tamamlanmış vektör bulunca (en iyi ve ikinci en iyi için iki tane), $\chi^2$ bunların en kötüsünün uzaklığına eşitlenir. Daha iyi olan her vektör elipsoidi küçültür.

```text
level k, given the integers above it and their sum S:
    c = conditional estimate (17.15);  z = round(c)
    repeat
        T = S + (c - z)^2 / d[k]
        if T >= chi2:  return                      (all further integers are worse)
        if k > 1:      do level k-1 with the sum T
        else:          store the vector; keep the best two; chi2 = distance of the second
        z = next nearest integer to c
```

*Elle.* Örneğimizde, dönüştürülmüş uzayda $\hat z_2=2.16$ olduğundan düzey 2'de ilk değer 2, toplam da $0.16^2/0.013=1.97$ olur. Düzey 1: $\hat z_{1|2}=-0.76-0.308\times0.16=-0.809$, ilk tam sayı $-1$, toplam $1.97+0.191^2/0.0308=3.15$. Bir sonraki tam sayı olan 0,
$1.97+21.28=23.25$ verir. İki adayımız oldu, dolayısıyla $\chi^2=23.25$. Düzey 1'deki bir sonraki tam sayı, $-2$, 48 verir. Düzey 2'ye dönüyoruz: bir sonraki tam sayı 3'tür ve $0.84^2/0.013=54.3$ verir. Bu dışarıdadır ve arama biter. En iyisi $(-1,2)$, yani $(5,3)$; ikinci en iyisi $(0,2)$, yani $(6,4)$ olur.

### 60 satırda LAMBDA

Aşağıdaki program son iki kısmın tamamını içerir. Hızlı olsun diye değil, okunsun diye yazılmıştır: her yer değiştirmeden sonra (17.21)'i kullanmak yerine çarpanlara ayırmayı yeniden hesaplar.

```python
def factor(Q):
    """Q = L' diag(d) L with L unit lower triangular, equation (17.12)."""
    Q, n = Q.copy(), len(Q)
    L, d = np.zeros((n, n)), np.zeros(n)
    for i in range(n - 1, -1, -1):
        d[i] = Q[i, i]
        L[i, :i + 1] = Q[i, :i + 1] / d[i]
        Q[:i, :i] -= d[i] * np.outer(L[i, :i], L[i, :i])
    return L, d


def decorrelate(Q):
    """Integer matrix Z that makes Z'QZ = L' diag(d) L nearly diagonal."""
    n = len(Q)
    L, d = factor(Q)
    Z = np.eye(n)
    j = n - 2
    while j >= 0:
        for i in range(j + 1, n):                       # integer Gauss transformations
            m = np.round(L[i, j])
            L[i:, j] -= m * L[i:, i]
            Z[:, j] -= m * Z[:, i]
        new = d[j] + L[j + 1, j] ** 2 * d[j + 1]        # equation (17.20)
        if new < 0.999999 * d[j + 1]:                   # exchange the ambiguities j and j + 1
            Z[:, [j, j + 1]] = Z[:, [j + 1, j]]
            L, d = factor(Z.T @ Q @ Z)
            j = min(j + 1, n - 2)
        else:
            j -= 1
    return Z, L, d


def search(L, d, z_float, count=2):
    """The `count` nearest integer vectors, their squared distances and the number of tried integers."""
    best, z, tried = [], np.zeros(len(d)), [0]

    def level(k, total, shift):
        centre = z_float[k] + shift[k]                  # conditional estimate, equation (17.15)
        zk = np.round(centre)
        step = 1.0 if centre >= zk else -1.0
        while True:
            tried[0] += 1
            t = total + (centre - zk) ** 2 / d[k]
            if len(best) == count and t >= best[-1][0]:
                return
            z[k] = zk
            if k > 0:
                level(k - 1, t, shift + (zk - centre) * L[k])
            else:
                best.append((t, z.copy()))
                best.sort(key=lambda b: b[0])
                del best[count:]
            zk += step                                  # zigzag: the next nearest integer
            step = -step - np.sign(step)

    level(len(d) - 1, 0.0, np.zeros(len(d)))
    return np.array([b[1] for b in best]), np.array([b[0] for b in best]), tried[0]


def integer_least_squares(a, Q):
    """The two best integer vectors for the float ambiguities a, and their squared distances."""
    Z, L, d = decorrelate(Q)
    whole = np.round(a)
    z, dist, _ = search(L, d, Z.T @ (a - whole))
    return np.round(np.linalg.solve(Z.T, z.T)).T + whole, dist
```

Üç sınama yapıyoruz: elle hesaplanan örnek, pygnsslab'daki uygulamayla karşılaştırılan 300 rastgele problem ve ilk kısımdaki 14 ambiguity.

```python
from pygnsslab.positioning import lambda_ar

Q2 = np.array([[0.173, 0.130], [0.130, 0.100]])
print("by hand:", *integer_least_squares(np.array([5.72, 3.56]), Q2))

rng = np.random.default_rng(1)
same = 0
for _ in range(300):
    n = rng.integers(2, 13)
    G = rng.normal(size=(n, 3))                          # n ambiguities that share three unknowns
    Q = 0.5 * G @ G.T + 0.01 * np.eye(n)
    a = rng.normal(scale=5.0, size=n)
    (z1, s1), (z2, s2) = integer_least_squares(a, Q), lambda_ar.lambda_search(a, Q)
    same += np.array_equal(z1, z2) and np.allclose(s1, s2)
print("identical results in", same, "of 300 random problems")

Z, L, d = decorrelate(Qa)
a = np.linalg.cholesky(Qa) @ rng.normal(size=14)          # float ambiguities; the true integers are zero
print("conditional sigma, original    :", np.sqrt(factor(Qa)[1]).round(2))
print("conditional sigma, decorrelated:", np.sqrt(d).round(2))
print("integers tried without decorrelation:", search(*factor(Qa), a)[2], " with:", search(L, d, a @ Z)[2])
```

```text
by hand: [[5. 3.]
 [6. 4.]] [ 3.152 23.252]
identical results in 300 of 300 random problems
conditional sigma, original    : [0.04 0.07 0.05 0.11 0.06 0.07 0.12 0.04 0.07 0.07 0.23 1.52 1.5  1.92]
conditional sigma, decorrelated: [0.15 0.15 0.15 0.14 0.15 0.13 0.13 0.15 0.15 0.16 0.15 0.14 0.15 0.14]
integers tried without decorrelation: 32788  with: 54
```

Dönüşüm bu aramayı 33 bin denemeden 54 denemeye indiriyor. Dönüşüm olmayınca arama önce üç kötü ambiguity'nin çok sayıda birleşimini dener, çünkü (17.23) sınırları onlar için geniştir. Bunların hemen hepsinin yanlış olduğunu ancak dördüncü düzeyde, koşullu standart sapmanın 1.5'ten
0.2 çevrime düştüğü yerde anlar. Sayı, simüle edilen float çözümün hatalarına bağlıdır, ama genel görünüm bağlı değildir. 30 veya 40 ambiguity ile dönüşüm olmadan arama yapmak pratikte imkânsızdır.

## 17.8 Tam sayıların doğru olma olasılığı nedir?

Kestirilen tam sayıların gerçek tam sayılar olma olasılığına **başarı oranı** (success rate) denir. Yalnız kovaryans matrisine bağlıdır. Dolayısıyla daha hiç ölçü yapılmadan hesaplanabilir.

**Bootstrapping.** Burada kesin bir formül vardır ([Teunissen, 1998][teunissen-1998]). $i$'den sonraki bütün tam sayılar doğruysa koşullu kestirimin hatası $w_i$'dir ve $|w_i|<\frac12$ ise yuvarlama doğrudur. Normal dağılımlı ve varyansı $d_i$ olan bir $w_i$ için bunun olasılığı şudur:

```math
P\left(|w_i|<\tfrac12\right)=2\,\Phi\left(\frac{1}{2\sqrt{d_i}}\right)-1=\mathrm{erf}\left(\frac{1}{2\sqrt{2d_i}}\right), \tag{17.24}
```

Burada $\Phi$ birikimli normal dağılım, erf ise hata fonksiyonudur ([ek A](appendix-a-mathematics.md)). $w_i$ değerleri korelasyonsuz ve normal dağılımlıdır, dolayısıyla bağımsızdır. Olasılıklar çarpılır:

```math
P_{\mathrm{B}}=\prod_{i=1}^n\left[2\,\Phi\left(\frac{1}{2\sqrt{d_i}}\right)-1\right]. \tag{17.25}
```

Tek bir çarpanın büyüklüğünü sezgisel olarak bilmek iyidir:

| $\sqrt{d_i}$ [çevrim] | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 0.40 | 0.50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| doğru tam sayının olasılığı | 0.9999994 | 0.9991 | 0.988 | 0.954 | 0.904 | 0.789 | 0.683 |

Koşullu standart sapma 0.1 çevrimse sonuç pratikte kesindir. 0.25 çevrimde yirmide biri yanlıştır; böyle 14 ambiguity varsa vektörlerin yarısında bir hata bulunur.

**Yuvarlama** için böyle bir formül yoktur, çünkü bileşenler korelasyonludur. **Tam sayı en küçük kareler** için de yoktur: (17.17)'deki bölgeler üzerinden integral almak gerekirdi. Ama 17.4 kısmı bunun en iyi kestirici olduğunu gösterdi. O halde:

```math
P_{\mathrm{ILS}}\ \ge\ P_{\mathrm{B}} . \tag{17.26}
```

*Dekorelasyondan sonra* hesaplanan bootstrapping başarı oranı, tam sayı en küçük kareler için bir alt sınırdır ve uygulamada bu sınır gerçek değere yakındır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 23. bölüm). Dekorelasyondan önce ise çok kötümser bir sınırdır.

Bir modelin gücünü tek bir sayıyla anlatan büyüklük, koşullu standart sapmaların geometrik ortalamasıdır: $\mathrm{ADOP}=(\prod\sqrt{d_i})^{1/n}=(\det\mathbf Q_{\hat a})^{1/(2n)}$, yani *ambiguity dilution of precision*. Parametrelerin nasıl seçildiğine bağlı değildir, çünkü Z-dönüşümü determinantı
değiştirmez. Örneğimizde 0.145 çevrimdir. [Odijk ve Teunissen (2008)][odijk-teunissen-2008] birçok baz türü için ADOP formülleri verir.

Bütün bunları simülasyonla kontrol ediyoruz: hataları kovaryans matrisinden çekiyor ve sayıyoruz.

```python
def success(d):
    """Bootstrapped success rate, equation (17.25)."""
    return float(np.prod([erf(1.0 / (2.0 * sqrt(2.0 * v))) for v in d]))


def bootstrap(a, L):
    """Sequential rounding of many float vectors (rows of a), equation (17.15)."""
    z, w = np.zeros_like(a), np.zeros_like(a)
    for i in range(a.shape[1] - 1, -1, -1):
        conditional = a[:, i] - w[:, i + 1:] @ L[i + 1:, i]
        z[:, i] = np.round(conditional)
        w[:, i] = conditional - z[:, i]
    return z


rng = np.random.default_rng(3)
a = rng.multivariate_normal([0, 0], Q2, 20000)             # float solutions; the truth is (0, 0)
Z, L, d = decorrelate(Q2)
right = lambda z: np.mean(~z.any(axis=1))
print("                 rounding  bootstrapping  formula")
print(f"original         {right(np.round(a)):8.4f}  {right(bootstrap(a, factor(Q2)[0])):13.4f}  {success(factor(Q2)[1]):7.4f}")
print(f"decorrelated     {right(np.round(a @ Z)):8.4f}  {right(bootstrap(a @ Z, L)):13.4f}  {success(d):7.4f}")
ils = np.array([search(L, d, v)[0][0] for v in a @ Z])
print(f"integer least squares  {right(ils):.4f}")
print(f"14 ambiguities: formula {success(factor(Qa)[1]):.4f} before and {success(decorrelate(Qa)[2]):.4f} after decorrelation")
```

```text
                 rounding  bootstrapping  formula
original           0.7726         0.8886   0.8862
decorrelated       0.9955         0.9959   0.9956
integer least squares  0.9959
14 ambiguities: formula 0.0134 before and 0.9907 after decorrelation
```

Simüle edilen ve hesaplanan değerler uyuşuyor. 14 ambiguity, tek bir epok ve 0.3 m'lik kod hassasiyetiyle tam sayılar en az %99 olasılıkla doğrudur; oysa her birinin belirsizliği tek başına birkaç çevrimdi.

## 17.9 Doğrulama: en iyisi yeterince iyi mi?

Tam sayı en küçük kareler her zaman bir yanıt verir. Saf gürültü verin, gürültüye en iyi uyan tam sayıları döndürür. Bu yüzden tam sayıların *kabul mü* edileceğine, yoksa float çözümde mi kalınacağına karar veren bir kurala ihtiyacımız var.

### Ratio test

En yaygın kural, en iyi adayı ikinci en iyi adayla karşılaştırır ([Euler ve Schaffrin, 1991][euler-schaffrin-1991]; [Verhagen ve Teunissen, 2013][verhagen-teunissen-2013]). En iyi tam sayı vektörünün uzaklığının karesi $R_1$, ikinci en iyininki $R_2$ olsun. Şu koşul sağlanıyorsa sonuç kabul edilir:

```math
\frac{R_2}{R_1}\ge k,\qquad R_i=(\hat{\mathbf a}-\check{\mathbf a}_i)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a}_i), \tag{17.27}
```

Buradaki sabit için örneğin $k=3$ alınır. Elle yaptığımız hesapta oran $23.25/3.15=7.4$ çıkar ve sonucu kabul ederiz. Düşünce sağlamdır: iki aday hemen hemen eşit ölçüde iyiyse hiçbirine güvenmemeliyiz.

Test geometrik olarak ne yapar? Tek bir ambiguity için $x=\hat a-\check a$ diyelim. İkinci en iyi tam sayının uzaklığı $1-|x|$ olur ve test, $(1-|x|)/|x|\ge\sqrt k$ ise kabul eder. Bu da şu demektir:

```math
|x|\le\frac{1}{1+\sqrt k}=0.366\quad\text{koşul: }k=3. \tag{17.28}
```

Demek ki ratio test, *bir tam sayının yakınında* bulunan float değerini kabul eder. Birden çok boyutta da durum aynıdır: her tam sayı vektörünün çevresinde bir kabul bölgesi vardır. Bu bölge pull-in region'ın içindedir ve ona benzer, ama kenarları eğridir; çünkü iki tam sayı vektörüne
uzaklıklarının oranı sabit olan noktalar düzlemde bir doğru değil, bir elips oluşturur.

![Güçlü ve zayıf bir modelin float çözümleriyle ratio test'in kabul bölgeleri](figures/ch17-ratio-regions.svg)

*Eşik değeri 3 olan ratio test (simülasyon). Bölgeler iki resimde de aynıdır, çünkü test kovaryans matrisinin ölçeğine bağlı değildir. Solda hassas bir float çözüm: kabul edilenler (yeşil) doğrudur. Sağda hassas olmayan bir float çözüm: kabul edilenlerin yarısı (kırmızı) yanlış bir tam sayı vektörünün yakınındadır.*

Resim, testin ne söylediğini ve ne söylemediğini gösteriyor.

* Float çözümün bir tam sayı vektörüne ötekilerin hepsinden belirgin biçimde daha yakın olduğunu söyler.
* Bu vektörün büyük olasılıkla doğru olduğunu **söylemez**. Hatası çok sayıda çevrim olan bir float çözüm de ara sıra *herhangi* bir tam sayı vektörüne yaklaşır ve o zaman oran büyük çıkar.
* $\mathbf Q_{\hat a}$ bir sabitle çarpılırsa iki uzaklığın oranı değişmez. Yani test, modelin hassasiyeti hakkında hiçbir şey bilmez. Başarı oranı (17.25) ise yalnız hassasiyeti bilir, eldeki veriyi hiç bilmez. İkisi birbirini tamamlar ve ikisi de gereklidir.

Sayalım. Gücü farklı modeller simüle ediyoruz: bir veya iki frekans, daha hassas veya daha az hassas kod.

```python
def simulate(Qa, trials, seed=5):
    """Ratios R2/R1 and correctness of the integers for simulated float ambiguities."""
    _, L, d = decorrelate(Qa)
    w = np.random.default_rng(seed).normal(size=(trials, len(d))) * np.sqrt(d)
    ratio, right = np.zeros(trials), np.zeros(trials, bool)
    for i, a in enumerate(w @ L):                           # rows of L'w, equation (17.14)
        z, dist, _ = search(L, d, a)
        ratio[i], right[i] = dist[1] / dist[0], not z[0].any()
    return ratio, right, success(d)


print("                          formula   right   ratio >= 3   wrong among these   threshold for 0.1 %")
for name, frequencies, sigma in [("1 frequency,  code 0.30 m", 1, 0.30), ("1 frequency,  code 0.05 m", 1, 0.05),
                                 ("2 frequencies, code 1.0 m", 2, 1.00), ("2 frequencies, code 0.3 m", 2, 0.30)]:
    ratio, right, p = simulate(covariance(*model(lam[:frequencies], sigma))[2], 6000)
    accepted = ratio >= 3.0
    wrong = np.sort(ratio[~right])[::-1]
    critical = max(wrong[int(0.001 * ratio.size)], 1.0) if wrong.size > 0.001 * ratio.size else 1.0
    share = (accepted & ~right).sum() / accepted.sum()
    print(f"{name}  {p:6.3f}  {right.mean():6.3f}  {accepted.mean():8.1%}  {share:14.1%}  {critical:20.2f}")
```

```text
                          formula   right   ratio >= 3   wrong among these   threshold for 0.1 %
1 frequency,  code 0.30 m   0.102   0.101      3.1%           81.2%                  7.01
1 frequency,  code 0.05 m   0.861   0.883     28.2%            1.2%                  4.11
2 frequencies, code 1.0 m   0.894   0.962     17.3%            0.0%                  1.62
2 frequencies, code 0.3 m   0.991   0.998     55.0%            0.0%                  1.08
```

Tabloyu satır satır okuyun. Bir frekans ve 0.3 m'lik kod hassasiyetiyle tek epok yetmez: tam sayılar on durumdan birinde doğrudur. (Simülasyondaki 0.101 değerinin 0.102 sınırının altında kalmasının bir anlamı yoktur: 6000 denemede simülasyonun kendisi 0.004 kadar saçılır.) Yine de çözümlerin
yüzde üçü ratio test'ten geçer ve *bunların çoğu yanlıştır*. İki frekansta bunun tersi olur. Tam sayılar hemen hemen her zaman doğrudur, ama neredeyse yarısı reddedilir. Aynı 3 sayısı ilk model için çok gevşek, son model için çok katıdır.

### Sabit başarısızlık oranı

Çare, eşiği modele göre seçmektir. Yanlış tam sayıları kabul etme olasılığını, örneğin %0.1 olarak, belirler ve hangi eşiğin bunu sağladığını simülasyonla buluruz. Buna *sabit başarısızlık oranlı ratio test* (ratio test with fixed failure rate) denir ([Verhagen ve Teunissen, 2013][verhagen-teunissen-2013]). Tablonun
son sütununda bu eşikler var. Eşik, ambiguity sayısına ve başarı oranına bağlıdır. Çok ambiguity'li güçlü bir modelde 1'e yaklaşır: o zaman tam sayılar test olmadan da yeterince kesindir.

İki uyarı. Simülasyonla bulunan eşik, kovaryans matrisi doğruysa geçerlidir. Uygulamada bu matris fazla iyimserdir (17.10 kısmı), bu yüzden simülasyonun verdiğinden daha büyük bir eşik kullanılır. Ayrıca *bütün* epoklar üzerinden düşük bir başarısızlık oranı, *kabul edilenler* arasında düşük bir hata oranı demek değildir. Az çözümün kabul edildiği zayıf bir modelde ikincisi büyük olabilir.

Başka testler de vardır. Örneğin *fark testi* (difference test), $R_2-R_1$ bir sınırı aşarsa kabul eder. Ratio test'in kullanmadığı kovaryans matrisi ölçeğini kullanır; bu yüzden bu ölçeğin doğru olmasına bağlıdır. Bu tür testler arasındaki seçim, eşiğin seçiminden daha az önemlidir.

### Kısmi ambiguity çözümü

Bütün ambiguity'leri çözmek gerekmez. Yeni doğmuş, kötü belirlenen bir uydu, ötekilerin çözülmesini engellememelidir. Dekorelasyondan sonra ambiguity'ler kabaca sıralıdır: koşullu varyansı en küçük olanlar sondakilerdir. Bu yüzden dönüştürülmüş ambiguity'lerin *sondan* başlayarak, başarı oranı (17.25)
%99 gibi bir sınıra ulaşan en büyük kümesini alır, aramayı yalnız bu kümede yapar ve sonucu test ederiz. Test başarısız olursa bir tane daha dışarıda bırakırız. Fixed çözüm (17.11)'den, $\mathbf C$ yerine $\mathbf Z^\top$'nin ilgili satırları konarak bulunur. Buna **kısmi ambiguity çözümü** (partial ambiguity resolution) denir
([Teunissen vd., 1999][teunissen-joosten-tiberius-1999]; [Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 23. bölüm).

Yöntemin kolayca gözden kaçan bir zayıflığı vardır. Konumun hassasiyeti yavaş yavaş gelmez.

```python
Qb, Qba, Qa = covariance(*model(lam, sigma_code=0.5))
Z, L, d = decorrelate(Qa)
print("fixed   success rate   sigma of the position (3D) [m]")
for k in (0, 3, 8, 12, 13, 14):
    C = Z[:, 14 - k:].T                                     # the k most precise combinations
    Q = Qb if k == 0 else Qb - Qba @ C.T @ np.linalg.solve(C @ Qa @ C.T, C @ Qba.T)
    print(f"{k:3d} {success(d[14 - k:]):13.4f} {np.sqrt(np.trace(Q)):18.3f}")
```

```text
fixed   success rate   sigma of the position (3D) [m]
  0        1.0000              2.048
  3        0.9909              1.503
  8        0.9785              0.972
 12        0.9735              0.310
 13        0.9722              0.220
 14        0.9701              0.012
```

Tam sayıların 14'ünden 13'ü çözülmüşken bile bu tek epoktaki konumun belirsizliği hâlâ 22 cm'dir. İğnenin açık kalan tek doğrultusu buna yeter. Santimetreyi ancak son tam sayı getirir. Demek ki "bazı ambiguity'ler çözüldü" ile "konum hassas" farklı ifadelerdir ve bir program ikincisini ayrıca kontrol etmelidir.

Buna yakın bir yöntem, *kendi başına* kesin olan ambiguity'leri çözer. Float değerin en yakın tam sayıya uzaklığı $x$, standart sapması $\sigma$ ise, en yakın tam sayının ikinci en yakına karşı olasılık oranı (odds), normal yoğunluğun iki değerinin oranıdır:

```math
\frac{p_1}{p_2}=\exp\left(\frac{(1-|x|)^2-x^2}{2\sigma^2}\right)=\exp\left(\frac{1-2|x|}{2\sigma^2}\right). \tag{17.29}
```

Uzun oturumlardan sonra çoğu ambiguity'nin olasılık oranı ezici büyüklüğe ulaşır. Bunlar birbiri ardına çözülebilir; her biri, koşullandırma yoluyla kalanları iyileştirir ve aramaya yalnız birkaç zor ambiguity kalır.

## 17.10 Yanlış tam sayılar

### Yanlış bir tam sayı ne yapar?

$\check{\mathbf a}$ gerçek değerden $\Delta\mathbf a$ kadar farklıysa fixed konum da şu kadar farklı çıkar:

```math
\Delta\mathbf b=\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\Delta\mathbf a , \tag{17.30}
```

Kovaryans matrisi (17.10) ise bu konuda hiçbir şey söylemez. Hâlâ milimetre vaat eder. Yanlış tam sayıları tehlikeli yapan budur: *yanlış bir fixed çözüm, doğru bir fixed çözümle tamamen aynı hassasiyette görünür.* Kalitesi düşük bir float çözümün hiç değilse uyarı niteliğinde büyük bir standart sapması vardır.

```python
Qb, Qba, Qa = covariance(*model(lam))
K = Qba @ np.linalg.inv(Qa)
Z, L, d = decorrelate(Qa)
print("one ambiguity wrong by 1 cycle: shift of the position [m]  squared distance")
for i in (0, 1, 11):
    e = np.eye(14)[i]
    print(f"   number {i:2d}                  {np.array2string(K @ e, precision=3, suppress_small=True):24s} {e @ np.linalg.solve(Qa, e):8.0f}")
z, dist, _ = search(L, d, np.zeros(14))
e = np.round(np.linalg.solve(Z.T, z[1])).astype(int)
print("nearest wrong vector:", e, "shift", (K @ e).round(2), " squared distance", dist[1].round(0))
```

```text
one ambiguity wrong by 1 cycle: shift of the position [m]  squared distance
   number  0                  [0.057 0.009 0.091]           509
   number  1                  [ 0.025 -0.019 -0.047]        215
   number 11                  [-0.057  0.009  0.13 ]        866
nearest wrong vector: [ 5  9 10  9  5  0  1  4  7  8  7  4  0  1] shift [ 0.01 -1.3   0.35]  squared distance 44.0
```

Tek bir yanlış ambiguity konumu santimetrelerden desimetrelere varan miktarda kaydırır, ama öteki uydularla güçlü biçimde çelişir: uzaklığın karesi 200 ile 900 arasındadır. Aramanın onu seçmesi pek olası değildir. Tehlikeli aday, en yakın olandır. Gerçek değerden hemen hemen *bütün* ambiguity'lerde
ayrılır ve bunlar birlikte, kaymış bir konuma uyacak biçimde yanlıştır; buradaki kayma 1.3 m'dir. Yanlış bir çözümün çoğu zaman neden bir süre yanlış kaldığını da bu açıklar: bütün uydular birbiriyle uyuşur.

### Fazla güven

Buraya kadarki her şey $\mathbf Q_{\hat a}$'ya dayanır. Kovaryans matrisi fazla iyimserse başarı oranı fazla yüksek, kısmi küme fazla büyük olur ve elipsoit gerçek değeri içermez. Bir süre ölçü yapıldıktan sonra matris hemen her zaman fazla iyimserdir ve bunun tek bir nedeni vardır: ardışık epokların hataları
*korelasyonludur* ([4. bölüm](04-least-squares.md), 4.8 kısmı). Kodu bozan yansımalar saniyeden saniyeye değil, dakikalar içinde değişir. Troposfer ve iyonosfer için de aynısı geçerlidir. Hataların bağımsız olduğunu varsayan bir filtre, 100 epok sonra ortalama kodun tek bir ölçüden on kat daha iyi olduğuna
inanır (17.1 kısmı). Hata 100 epokun hepsinde aynıysa ortalama hiç de daha iyi değildir.

Bunu simüle ediyoruz: kovaryans matrisi 0.05 m'lik bir kod hatası varsayıyor (36 epokta ortalaması alınmış 0.3 m), ama gerçek hata ortalamayla azalmamış, hâlâ 0.3 m.

```python
def overconfident(frequencies, assumed, real, trials=4000):
    Ab, Aa, R = model(lam[:frequencies], assumed)
    A, W = np.hstack([Ab, Aa]), np.linalg.inv(R)
    Q = np.linalg.inv(A.T @ W @ A)
    estimator = (Q @ A.T @ W)[3:]                          # float ambiguities from the observations
    Z, L, d = decorrelate(Q[3:, 3:])
    root = np.linalg.cholesky(model(lam[:frequencies], real)[2])
    noise = np.random.default_rng(1).normal(size=(trials, len(R)))
    results = [search(L, d, a) for a in noise @ root.T @ estimator.T @ Z]
    right = np.array([not z[0].any() for z, _, _ in results])
    ratio = np.array([s[1] / s[0] for _, s, _ in results])
    misfit = np.array([s[0] / len(d) for _, s, _ in results])
    ok = ratio >= 3.0
    print(f"{frequencies}      {assumed:.2f}  {real:.2f}   {success(d):6.3f}  {right.mean():6.3f}  {ok.mean():8.1%}"
          f"  {(ok & ~right).sum() / ok.sum():12.1%}   {np.median(misfit):8.1f}")


print("freq.  assumed  real  formula   right  accepted  wrong of these   median of R1/n")
overconfident(1, 0.05, 0.05)
overconfident(1, 0.05, 0.30)
overconfident(2, 0.30, 0.30)
overconfident(2, 0.10, 1.00)
```

```text
freq.  assumed  real  formula   right  accepted  wrong of these   median of R1/n
1      0.05  0.05    0.861   0.876     29.8%          0.9%        0.9
1      0.05  0.30    0.861   0.040      2.8%         86.5%        1.8
2      0.30  0.30    0.991   0.999     55.6%          0.0%        1.0
2      0.10  1.00    1.000   0.109      1.6%          3.2%        5.4
```

İkinci satırda formül hâlâ %86 vaat ediyor. Gerçekte %4'ü doğrudur ve ratio test'ten geçen çözümlerin onda dokuza yakını yanlıştır. İki frekansta test çok daha iyi bir bekçidir, çünkü yanlış adaylar 14 ölçünün hepsine nadiren uyar; ama geçirdiği birkaç çözüm artık kesin değildir. Çareler şunlardır:

* kod için gerçekçi bir standart sapma: binalar arasında hareket eden bir antende, açık bir çatıdakinden daha büyük;
* modelde daha uzun korelasyon süreleri veya daha az ölçü (30 s'de bir epok, yansımalar hakkında 30 s'de 30 epokla hemen hemen aynı bilgiyi verir);
* başarı oranları hesaplanırken standart sapmalarda bir güvenlik çarpanı;
* sonuca bir bakış: fixed çözüm float çözümle, önceki epoklarla, başka bir uydu kümesiyle uyuşuyor mu?

### Tam sayılar float çözüme uyuyor mu?

Tablonun son sütunu, hiçbir maliyeti olmayan bir teste işaret ediyor. Kabul edilen tam sayıların uzaklığının karesi, tam sayıların sayısına bölünür:

```math
\frac{R_1}{n}=\frac1n(\hat{\mathbf a}-\check{\mathbf a})^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a}), \tag{17.31}
```

Kovaryans matrisi ve tam sayılar doğruysa bu değer 1 dolayında olmalıdır, çünkü
$(\hat{\mathbf a}-\mathbf a)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a)$ ifadesi $n$ standart normal değişkenin kareleri toplamıdır: ortalaması $n$ olan bir ki-kare dağılımı ([ek A](appendix-a-mathematics.md)). Buna **uyumsuzluk** (misfit) diyoruz. Hatalar varsayılandan $s$ kat büyükse
doğru tam sayıların uyumsuzluğu yaklaşık $s^2$ olur.

Uyumsuzluk, ratio test'in göremediği bir hata türünü bulur. Bir filtrenin saatlerdir çalıştığını ve formal standart sapmalarının 0.01 çevrim olduğunu düşünelim. Bir ambiguity'de bias var; diyelim ki gerçek tam sayısından 0.8 çevrim uzakta. Bir sonraki tam sayıya ise 0.2 çevrim uzaktadır. Çok küçük formal sigma ile
olasılık oranı (17.29) ezici çıkar ve ambiguity kendi başına, yanlış tam sayıya sabitlenir. Sonra öteki bütün ambiguity'ler bu yanlış değere göre koşullandırılır ve onunla birlikte sürüklenir. Kendi aralarında yine uyuşurlar; bu yüzden ikinci en iyi vektör en iyisinden çok daha kötüdür ve oran mükemmeldir. Ama
yanlış adımın kendisi uzaklığın karesine $(0.2/0.01)^2=400$ eklemiştir ve bu toplam kalır. O zaman 20 ambiguity ile uyumsuzluk 1 yerine en az 20 olur.

Sınır nerede olmalı? Kuramda 2 dolayında. Uygulamada saatlerce süren filtrelemeden sonra formal kovaryans matrisleri o kadar iyimserdir ki sınırı deneyimle bulmak gerekir. pygnsslab ile PPP'de yapılan ölçümlere göre doğru çözümlerin uyumsuzluğu 87'ye kadar çıkıyor; bu, formal hatalardan dokuz kat büyük hatalara karşılık gelir.
Az önce anlatılan türden yanlış çözümlerde ise değer 476 ve üzerindeydi. Yazılım 200'ün üzerini reddeder, ama önce aramayı bütün ambiguity'lerle birlikte yineler; bu çoğu zaman doğru tam sayıları bulur. Aynı inceleme yöntemin sınırını da gösteriyor: geriye kalan 57 yanlış epokun uyumsuzluğu en çok 15'ti.
Bunlar float çözümle çelişmiyordu ve bu türden hiçbir test onları bulamaz.

## 17.11 Sık yapılan hatalar

* **"Oran 10, demek ki tam sayılar doğru."** Oran iki adayı karşılaştırır. Zayıf bir modelde rastlantıyla büyük olabilir, sistematik bir hata varsa yanlış bir vektör için de büyük çıkabilir.
* **Korelasyonlu ambiguity'leri yuvarlamak.** Tek tek standart sapmaların büyüklüğü az şey söyler. Özgün ambiguity'lerin kesirli kısımlarının küçük olması da öyle.
* **Determinantı $\pm1$ olmayan bir dönüşüm kullanmak.** $N_1+N_2$ ve $N_1-N_2$ gibi çiftler, hiçbir $N_1$, $N_2$ tam sayısının karşılık gelmediği çözümlere izin verir.
* **Başarı oranını özgün sıralamayla hesaplamak.** (17.26) sınırı ancak dekorelasyondan sonra işe yarar.
* **$\mathbf Q_{\check b}$'yi doğruluk diye bildirmek.** Bu matris, tam sayıların ve modelin doğru olması koşuluyla geçerlidir.
* **Ambiguity'lerin her şeyden önce tam sayı olması gerektiğini unutmak.** Uyduların ve alıcıların faz bias'ları, yanlış bir anten modeli veya modellenmemiş wind-up onları kesirli yapar. Hiçbir arama bunu onaramaz. Tam sayı özelliğinin nasıl geri kazanıldığı sonraki iki bölümün konusudur.

## Özet

* Faz hassastır, ama tam çevrim sayısı belli değildir. Tam sayılar bilinince milimetre hassasiyetinde bir uzaklığa dönüşür. Tek epokta konum $\sigma_P/\sigma_L\approx100$ kat iyileşir.
* En küçük kareler normu residual'lara, ambiguity'lere ve geri kalana ayrılır; denklem (17.8). Bu yüzden sıra şöyledir: float çözüm, tam sayı kestirimi
  $\min(\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)$, fixed çözüm
  $\check{\mathbf b}=\hat{\mathbf b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a})$.
* $\mathbf Q_{\hat a}=\mathbf L^\top\mathbf D\mathbf L$ ayrıştırması koşullu varyansları içerir. Bootstrapping sırayla yuvarlar; başarı oranı $\prod(2\Phi(\frac{1}{2\sqrt{d_i}})-1)$ olur.
* Bu tür kestiriciler içinde başarı oranı en yüksek olan, tam sayı en küçük karelerdir. Dekorelasyondan sonraki bootstrapping başarı oranı bunun alt sınırıdır.
* Z-dönüşümü, ambiguity'lerin yerine determinantı $\pm1$ olan tam sayılı kombinasyonlarını koyar. Tam sayılı Gauss adımları ve komşuların yer değiştirmesi elipsoidi yuvarlaklaştırır, aramayı kısaltır.
* Ratio test kararın ne kadar net olduğunu ölçer, doğru olma olasılığını değil. Sabit bir eşik zayıf modeller için çok gevşek, güçlü modeller için çok katıdır.
* Kısmen çözülmüş bir çözümün konumu hâlâ float olabilir.
* Kovaryans matrisleri fazla iyimserdir, çünkü hatalar zaman içinde korelasyonludur. Tam sayıları float çözümle karşılaştırın (uyumsuzluk) ve gerçekçi standart sapmalar seçin.

## Alıştırmalar

**17.1** Bir epok, $f$ frekansta kod ve faz, iyonosfer yok, her fazın kendi ambiguity'si var. Bütün uyduların ölçülerinin kovaryans matrisleri $\sigma_P^2\mathbf C$ (kod) ve $\sigma_L^2\mathbf C$ (faz) olsun. Float konumun kovaryans matrisinin
$\sigma_P^2/f\cdot(\mathbf G^\top\mathbf C^{-1}\mathbf G)^{-1}$ olduğunu ve fixed konumun $\sqrt{1+\sigma_P^2/\sigma_L^2}$ kat daha hassas olduğunu gösterin.

**17.2** Bir ambiguity'nin float değeri 7.31, standart sapması $\sigma=0.12$ çevrim. 7'nin 8'e karşı olasılık oranı nedir? Bu $\sigma$ ile yuvarlamanın genel olarak doğru olma olasılığı nedir? $\sigma=0.4$ için yineleyin.

**17.3** İki ambiguity'nin varyansları 0.101 ve 0.050, kovaryansı 0.070'tir (çevrim kare). Bunları elle dekorele edin. $\mathbf Z^\top$'yi, yeni kovaryans matrisini, önceki ve sonraki korelasyonu, önceki ve sonraki bootstrapping başarı oranlarını verin.

**17.4** $\mathbf z=(4N_1-5N_2, N_1-N_2)$ izin verilen bir dönüşüm müdür? Tersini bulun. Fazlar GPS L1 ve L2 ise iki kombinasyonun dalga boyları nedir? ($iN_1+jN_2$'nin dalga boyu $c/(if_1+jf_2)$ kadardır.)

**17.5** Bir ambiguity, gerçek değeri 0, $\sigma=0.5$ çevrim, $k=3$ ile ratio test. Testin kabul etme olasılığını ve kabul edilen bir tam sayının yanlış olma olasılığını hesaplayın. $\sigma=0.1$ için yineleyin. ((17.28)'i kullanın ve $\pm1$, $\pm2$ tam sayıları üzerinden toplayın.)

**17.6** Bootstrapping sonucunun ambiguity'lerin sırasına bağlı olduğunu, tam sayı en küçük karelerinkinin ise bağlı olmadığını gösterin. 17.6 kısmındaki kovaryans matrisini $\hat{\mathbf a}=(5.55, 3.42)$ ile kullanın; bir kez ikinci, bir kez birinci ambiguity'den başlayın.

**17.7** (Bilgisayar) Bu bölümün fonksiyonlarını kullanarak tek epoktaki başarı oranının uydu sayısına nasıl bağlı olduğunu bulun. İlk 5, 6, 7 ve 8 uyduyu, bir ve iki frekansı, $\sigma_P=0.3$ m değerini alın. Hangisi daha çok yardımcı olur: ikinci frekans mı, üç uydu daha mı?

**17.8** (Bilgisayar) İlk örnekteki konumun yerine, her koordinatı 2 cm'ye kadar önceden bilinen bir konum koyun (bu bilgiyi normal denklemlere ekleyin). Özgün ambiguity'lerin standart sapmaları ve *bir* frekansla başarı oranı nasıl değişir? Bu, sinyalleri bir an için kaybeden bir alıcı için ne anlama gelir?

## Nerede kullanılıyor

* `positioning/lambda_ar.py`: `_ltdl` (17.12), (17.20) ve (17.21) güncellemeleriyle `decorrelate`, `_search` (önce derine inme, zikzak, daraltma), `lambda_search`, `bootstrap_success_rate` (17.25), `partial_lambda` (kısmi çözüm), `ratio_test` ve `fixed_failure_ratio` (%0.1 başarısızlık oranı için, gerçek PPP epoklarının kovaryans
  matrisleriyle simüle edilmiş eşikler). Elipsoidin başlangıç değeri bootstrapping çözümünden ve komşularından gelir; ratio test için yapılan arama, uzaklığı en iyi uzaklığın belli bir katının altında kalan adaylarla sınırlıdır.
* `positioning/ambiguity.py`: `Resolver.fix_direct` ve `Resolver.fix` uydular arası farkları kurar, `_sequential_rounding` kesin olanları (17.29) ile çözer (üç katına çıkarılmış sigma ile 0.9999 olasılık), `_condition` (17.11)'i uygular. Kurallar `ARConfig` içindedir: `ratio` = 3 veya `"ffrt"`, `success_rate` = 0.99, `min_fixed` = 4,
  `max_sigma_factor` (kısmi bir çözüm, konumu tam çözümün hassasiyetine yaklaştırmalıdır), PPP'de `max_misfit` = 200 (17.31).
* Basitleştirmeler: fixed kovaryans matrisi, tam sayıların kesin olduğunu varsayar. `"ffrt"` eşikleri en az 1.5 olarak kullanılır, çünkü gerçek hatalar formal hatalardan büyüktür. Ayrıntılar ve testler `studies/ppp_ar_convergence` klasöründedir.

## Okuma önerileri

* [Teunissen (1995)][teunissen-1995]: LAMBDA yöntemi, normun parçalara ayrılması ve dekorelasyon.
* [Chang vd. (2005)][chang-2005]: MLAMBDA, daha hızlı indirgeme ve daraltmalı arama.
* [Teunissen (1998)][teunissen-1998]: yuvarlamanın ve bootstrapping'in başarı olasılığı.
* [Teunissen (1999)][teunissen-1999]: tam sayı en küçük karelerin en iyi olduğunun kanıtı.
* [Odijk ve Teunissen (2008)][odijk-teunissen-2008]: baz modellerinin ADOP değeri.
* [Verhagen ve Teunissen (2013)][verhagen-teunissen-2013]: ratio test ve sabit başarısızlık oranı.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: bu kitabın bütün konularına bölümler ayıran el kitabı.

[chang-2005]: appendix-e-bibliography.md#chang-2005
[de-jonge-tiberius-1996]: appendix-e-bibliography.md#de-jonge-tiberius-1996
[euler-schaffrin-1991]: appendix-e-bibliography.md#euler-schaffrin-1991
[odijk-teunissen-2008]: appendix-e-bibliography.md#odijk-teunissen-2008
[teunissen-1995]: appendix-e-bibliography.md#teunissen-1995
[teunissen-1998]: appendix-e-bibliography.md#teunissen-1998
[teunissen-1999]: appendix-e-bibliography.md#teunissen-1999
[teunissen-joosten-tiberius-1999]: appendix-e-bibliography.md#teunissen-joosten-tiberius-1999
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[verhagen-teunissen-2013]: appendix-e-bibliography.md#verhagen-teunissen-2013
