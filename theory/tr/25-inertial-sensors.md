# 25. Uydular ve ataletsel sensörler

Bir araba köprünün altından geçiyor. Beş saniye boyunca hiç uydu yok, sonra alıcı her şeye baştan başlamak zorunda: yeni ambiguity'ler, metrelerce hatalı konumlar. Oysa araba şaşırtıcı hiçbir şey yapmadı. Arka koltukta gözleri kapalı oturan biri bile arabanın aşağı yukarı nereye gittiğini söyleyebilirdi, çünkü ivme ve dönme *hissedilir*. *Ataletsel ölçme birimi* (inertial measurement unit, IMU) de bunları hisseder ve saniyede yüz kez ölçer. Bu bölüm, bu ölçülerin nasıl bir yörüngeye dönüştüğünü, bu yörüngenin neden zamanla saptığını ve uydularla IMU'nun birlikte neden her birinin tek başına verdiğinden fazlasını verdiğini anlatıyor.

Bize gerekenler: [3. bölümdeki](03-coordinates.md) Dünya'ya bağlı eksenler ve yerel eksenler, [5. bölümdeki](05-kalman-filter.md) Kalman filtresi ve smoother, bir de tam sayı ambiguity'li bazlar ([17.](17-integer-ambiguities.md) ve [18. bölüm](18-baselines.md)).

## 25.1 Zayıf yanları birbirine zıt iki yöntem

| | uydular | ataletsel sensörler |
|---|---|---|
| ne ölçülür | uzaklıklar | özgül kuvvet ve dönme |
| konum | mutlak | yalnız başlangıçtan beri olan değişim |
| hata | santimetrelerden metrelere, büyümez | bir saniyede çok küçük, sonra gittikçe hızlanarak büyür |
| ölçü sıklığı | saniyede 1 ila 10 | saniyede 100 ve üstü |
| neden etkilenir | binalar, ağaçlar, tüneller, sinyal karışması | dışarıdan hiçbir şeyden |
| duruş (attitude) | yalnız birkaç antenle | evet |

Birinin kötü olduğu yerde öteki iyidir. IMU konumu kesintilerin içinden taşır ve hangi uydu ölçüsünün doğru olamayacağını gösterir. Uydular da sapmayı durdurur ve sensörlerin hatalarını ortaya çıkarır.

Yalnız ataletsel sensörlerle yörünge hesaplamaya *ataletsel navigasyon* (inertial navigation), bunu yapan cihaza *ataletsel navigasyon sistemi* (inertial navigation system, INS) denir. Temel ders kitapları [Groves (2013)][groves-2013] ile [Farrell ve Barth (1999)][farrell-barth-1999] kitaplarıdır.

## 25.2 IMU ne ölçer

Bir IMU'da birbirine dik üç eksenin her biri için bir *jiroskop* (gyroscope) ve bir *ivmeölçer* (accelerometer), yani toplam üçer tane bulunur. Bu eksenlere **gövde eksenleri** (body axes) diyoruz ve şöyle seçiyoruz:

* birinci eksen: ileri,
* ikinci eksen: sağa,
* üçüncü eksen: aşağı.

**Jiroskoplar** her eksen etrafındaki açısal hızı, $\boldsymbol\omega$'yı ölçer. "Neye göre dönme?" diye sormakta haklısınız. Yıldızlara göre, daha doğrusu dönmeyen eksenlere göre. Bu yüzden masanın üstünde duran bir jiroskop Dünya'nın dönmesini, saatte 15°'yi ölçer.

**İvmeölçerler** ivmeyi ölçmez. Kutunun içinde yayla tutulan küçük bir kütle düşünün. Yay, kütlenin kutuyla birlikte kalması için kutunun uyguladığı kuvveti gösterir. Serbest düşmede kutu ivmelendiği hâlde yay hiçbir şey göstermez. Masanın üstünde ise hiçbir şey kıpırdamadığı hâlde yukarı doğru 9.8 m/s² gösterir. Yayın gösterdiği şeye **özgül kuvvet** (specific force) denir:

```math
\mathbf f=\mathbf a-\mathbf g , \tag{25.1}
```

yani ivme $\mathbf a$ eksi yerçekimi $\mathbf g$. Kutunun içindeki hiçbir alet bu ikisini birbirinden ayıramaz. Bunun, bütün bölüme yön veren iki sonucu var:

* İvmeyi elde etmek için yerçekimini bir modelden alıp eklememiz gerekir. Bunun için de *gövde eksenlerinde* aşağının neresi olduğunu bilmeliyiz. Demek ki duruştaki hata ivmede hataya dönüşür.
* Araç dururken ivmeölçerler aşağının neresi olduğunu gösterir.

Bir örnek. Araç eğimli bir yolda duruyor. Sağa doğru 1.5° yatmış, burnu da 2.0° aşağı bakıyor.

```python
import numpy as np

omega, lat, g = 7.292115e-5, np.radians(41.0), 9.80
roll, pitch = np.radians([1.5, -2.0])
f = g * np.array([np.sin(pitch), -np.sin(roll) * np.cos(pitch), -np.cos(roll) * np.cos(pitch)])      # forward, right, down
print("specific force at rest [m/s^2]:", f.round(3), " its size:", np.linalg.norm(f).round(3))
measured = f + [0.03, 0.0, 0.0]                                                    # a small error of the forward sensor
print("roll and pitch computed from it [deg]: %.2f and %.2f" % tuple(np.degrees([np.arctan2(-measured[1], -measured[2]), np.arcsin(measured[0] / g)])))
print("rotation of the Earth [deg/h]: north %.1f, down %.1f" % tuple(np.degrees([omega * np.cos(lat), -omega * np.sin(lat)]) * 3600))
```

```text
specific force at rest [m/s^2]: [-0.342 -0.256 -9.791]  its size: 9.8
roll and pitch computed from it [deg]: 1.50 and -1.82
rotation of the Earth [deg/h]: north 11.4, down -9.9
```

Üçüncü bileşen eksidir, çünkü kuvvet yukarı, üçüncü eksen aşağı bakar. 0.03 m/s² büyüklüğünde bir sensör hatası sonucu $0.03/9.8=0.003$ rad, yani 0.18° eğer. Bu oranı aklınızda tutun. *Yerçekiminin %1'i kadar bir yatay ivme ile 0.57°'lik bir eğim, IMU için aynı görünür.*

## 25.3 Duruş

Duruş (attitude), gövde eksenleri ile hesap yaptığımız eksenler arasındaki dönmedir. Onu, gövde eksenlerindeki bileşenleri Dünya'ya bağlı eksenlerdeki bileşenlere çeviren bir $\mathbf C$ matrisiyle gösteriyoruz:

```math
\mathbf v^{\text{Dünya}}=\mathbf C\,\mathbf v^{\text{body}} . \tag{25.2}
```

İnsanlar kuzey, doğu ve aşağı eksenlerine göre üç açıyı yeğler: **heading** $\psi$ (kuzeyden saat yönünde), **pitch** $\theta$ (burun yukarı) ve **roll** $\phi$ (sağ yan aşağı). Araç yerel eksenlerden başlayarak önce düşey etrafında heading kadar, sonra kendi sağ ekseni etrafında pitch kadar, sonra ileri ekseni etrafında roll kadar döndürülür:

```math
\mathbf C^{\text{NED}}=
\begin{pmatrix}\cos\psi&-\sin\psi&0\\\sin\psi&\cos\psi&0\\0&0&1\end{pmatrix}
\begin{pmatrix}\cos\theta&0&\sin\theta\\0&1&0\\-\sin\theta&0&\cos\theta\end{pmatrix}
\begin{pmatrix}1&0&0\\0&\cos\phi&-\sin\phi\\0&\sin\phi&\cos\phi\end{pmatrix}. \tag{25.3}
```

Açılar insanlar içindir. Hesap matrisle yapılır, çünkü burun dimdik yukarı baktığında açılar işe yaramaz.

**Bir vektörle dönme.** $\boldsymbol\varphi$, doğrultusu dönme ekseni, uzunluğu $\varphi$ dönme açısı olan bir vektör olsun. Bu dönmenin matrisi şudur:

```math
\mathbf R(\boldsymbol\varphi)=\mathbf I+\frac{\sin\varphi}{\varphi}[\boldsymbol\varphi\times]+\frac{1-\cos\varphi}{\varphi^2}[\boldsymbol\varphi\times]^2,\qquad
[\boldsymbol\varphi\times]=\begin{pmatrix}0&-\varphi_3&\varphi_2\\\varphi_3&0&-\varphi_1\\-\varphi_2&\varphi_1&0\end{pmatrix}. \tag{25.4}
```

$[\boldsymbol\varphi\times]$ matrisi vektörel çarpım yapar: $[\boldsymbol\varphi\times]\mathbf a=\boldsymbol\varphi\times\mathbf a$. Küçük açılarda $\mathbf R(\boldsymbol\varphi)\approx\mathbf I+[\boldsymbol\varphi\times]$ olur. Bu biçimi sık kullanacağız.

**Sıra önemlidir.** Bir kitabı önce bir eksen, sonra başka bir eksen etrafında 90° çevirin, sonra aynısını ters sırayla yapın: sonuçlar farklıdır. Bu yüzden bir saniyelik açısal hızları her eksende ayrı ayrı toplayıp toplamlarla döndürmek, dönme ekseni hep aynı kalmadıkça, doğru değildir. Art arda gelen iki kısa dönmenin bileşkesi olan dönmenin vektörü şudur:

```math
\boldsymbol\varphi\approx\boldsymbol\varphi_1+\boldsymbol\varphi_2+\tfrac12\,\boldsymbol\varphi_1\times\boldsymbol\varphi_2 . \tag{25.5}
```

Son terime **coning** düzeltmesi denir ([Savage, 1998a][savage-1998a]). Adını, büyük olduğu bir hareketten alır: bir koninin yüzeyinde dolaşan eksen. Bu eksen boyunca duran jiroskop hiçbir şey göstermez, ama gövde yine de onun etrafında döner. Titreyen araçlar bunu sürekli yapar. Örnekte bir eksen, 1°'lik bir koninin üzerinde saniyede beş kez dolaşıyor.

```python
def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def turn(phi):
    a = np.linalg.norm(phi)
    if a < 1e-12:
        return np.eye(3) + skew(phi)
    return np.eye(3) + np.sin(a) / a * skew(phi) + (1 - np.cos(a)) / a**2 * skew(phi) @ skew(phi)


x, y = np.radians([90.0, 0, 0]), np.radians([0, 90.0, 0])
print("the order matters: the third axis goes to", (turn(x) @ turn(y))[:, 2].round() + 0.0, "or to", (turn(y) @ turn(x))[:, 2].round() + 0.0)

size, rate, dt = np.radians(1.0), 2 * np.pi * 5.0, 0.005                         # 200 measurements per second
t = np.arange(12001) * dt
w = size * rate * np.column_stack([-np.sin(rate * t), np.cos(rate * t), np.zeros_like(t)])     # third gyroscope: always zero
exact, sums, corrected = np.eye(3), np.eye(3), np.eye(3)
for k in range(0, 12000, 20):                                                     # steps of 0.1 s
    small = 0.5 * (w[k:k + 20] + w[k + 1:k + 21]) * dt
    for phi in small:
        exact = exact @ turn(phi)
    before = np.vstack([np.zeros(3), np.cumsum(small, axis=0)[:-1]])               # rotation since the beginning of the step
    sums = sums @ turn(small.sum(axis=0))
    corrected = corrected @ turn(small.sum(axis=0) + 0.5 * np.cross(before, small).sum(axis=0))
print("turned about the third axis after 60 s [deg]: true %.2f, with sums %.2f, with the correction %.2f"
      % tuple(np.degrees(np.arctan2(m[1, 0], m[0, 0])).round(2) + 0.0 for m in (exact, sums, corrected)))
```

```text
the order matters: the third axis goes to [1. 0. 0.] or to [ 0. -1.  0.]
turned about the third axis after 60 s [deg]: true 16.31, with sums 0.00, with the correction 16.31
```

Her bir ölçü kusursuz olduğu hâlde, düzeltme olmasaydı heading bir dakika sonra 16° yanlış olurdu.

## 25.4 Ölçülerden yörüngeye

Hesabı Dünya'ya bağlı eksenlerde yapıyoruz, çünkü uydular o eksenlerde verilir. Bu eksenler Dünya'nın açısal hızı $\boldsymbol\omega_E$ ile döner. Denklemler şunlardır:

```math
\begin{aligned}
\dot{\mathbf C}&=\mathbf C\,[\boldsymbol\omega\times]-[\boldsymbol\omega_E\times]\,\mathbf C\\
\dot{\mathbf v}&=\mathbf C\,\mathbf f+\mathbf g(\mathbf r)-2\,\boldsymbol\omega_E\times\mathbf v\\
\dot{\mathbf r}&=\mathbf v .
\end{aligned} \tag{25.6}
```

Yukarıdan aşağıya okuyalım:

* Duruş, ölçülen dönmeyle değişir. Dünya'nın dönmesi ölçünün içindedir ve çıkarılması gerekir.
* Hız, Dünya'ya bağlı eksenlere döndürülmüş özgül kuvvet ile yerçekiminin toplamı kadar değişir. Bu, (25.1) denkleminin ivmeye göre çözülmüş hâlidir. Son terim, eksenlerimiz döndüğü için ortaya çıkan *Coriolis ivmesidir*. 30 m/s ile giden bir arabada 4 mm/s² olur. Küçüktür, ama bir dakikada 8 m eder.
* $\mathbf g$, Dünya'nın çekimini ve merkezkaç ivmesini içerir. Kürenin çekimi ile [7. bölümdeki](07-orbits.md) $J_2$ teriminden oluşan bir formül, elipsoidin yerçekimiyle $10^{-6}$ m/s²'den iyi uyuşur. Gerçek yerçekimi bundan tipik olarak $10^{-4}$ m/s²'nin birkaç katı kadar ayrılır. Bunu yalnız en iyi sensörler fark eder.

Bu çalışma biçimine **strapdown** navigasyon denir: sensörler araca sabitlenir ("strapped down"), dönmeyi bilgisayar izler. Eski sistemlerde sensörler motorlarla yatay tutulurdu.

**Adım adım.** Ölçüler saniyede 100 kez ya da daha sık gelir. Filtrenin adımı daha uzun, örneğin 0.1 s olabilir. Bir adımın içindeki ölçüler toplanır:

1. Açısal hızlardan, coning düzeltmesiyle (25.5) birlikte, dönme vektörü $\boldsymbol\varphi$.
2. Hız değişimi $\Delta\mathbf v$, *adımın başındaki* gövde eksenlerinde. Her küçük parça $\mathbf f\Delta t$, o andan beri dönmüş olan eksenlerde ölçülmüştür, bu yüzden geri döndürülür: $\Delta\mathbf v=\sum\left(\mathbf f\Delta t+\boldsymbol\varphi_{\text{şimdiye dek}}\times\mathbf f\Delta t\right)$. İkinci parçaya *sculling* düzeltmesi denir ([Savage, 1998b][savage-1998b]).
3. Hız, konum ve duruş (25.6) ile ilerletilir.

## 25.5 Hatalar nasıl büyür

Bir araç dursun ya da yavaş gitsin ve bir ivmeölçerin sabit bir hatası, $b_a$ büyüklüğünde bir *bias'ı* olsun. İki kez integral alınca konum hatası bulunur:

```math
\delta r=\tfrac12\,b_a\,t^2 . \tag{25.7}
```

Bias'ı $b_g$ olan bir jiroskop, hesaplanan eksenleri $b_gt$ kadar eğer. Bu eğim yüzünden yerçekiminin $g b_gt$ kadarı yatay ivme sanılır. İki integral daha alalım:

```math
\delta r=\tfrac16\,g\,b_g\,t^3 . \tag{25.8}
```

Bir IMU'nun kalitesini jiroskopların belirlemesinin nedeni bu üçüncü kuvvettir. Son olarak gürültü. Beyaz gürültünün toplamı bir random walk'tur ([5. bölüm](05-kalman-filter.md)). Veri sayfaları bunun büyüklüğünü, derece bölü karekök saat biriminde *angle random walk* $N_g$ ve *velocity random walk* $N_a$ olarak verir. $t$ süresi sonunda açının standart sapması $N_g\sqrt t$ olur. Random walk'ların integralini alarak şunu buluruz (alıştırma 25.3):

```math
\sigma_r=N_a\sqrt{\frac{t^3}{3}}\qquad\text{ve}\qquad\sigma_r=g\,N_g\sqrt{\frac{t^5}{20}} . \tag{25.9}
```

Aşağıdaki program tipik sensörler için dördünün toplamını hesaplıyor. Bias'lar, 25.7 kısmındaki filtre onları kestirdikten sonra geriye kalanlardır.

```python
deg, mg = np.pi / 180, 9.81e-3
#              gyro bias [deg/h], accelerometer bias [mg], angle random walk [deg/sqrt(h)], velocity random walk [m/s/sqrt(h)]
classes = {"consumer": (60, 1.0, 1.5, 0.3), "industrial": (20, 0.3, 0.6, 0.1), "tactical": (1, 0.1, 0.1, 0.05), "navigation": (0.01, 0.03, 0.005, 0.02)}
print("position error [m] after    5 s     10 s     30 s     60 s    300 s")
for name, (bg, ba, ng, na) in classes.items():
    bg, ba, ng, na = bg * deg / 3600, ba * mg, ng * deg / 60, na / 60
    s = np.array([5.0, 10.0, 30.0, 60.0, 300.0])
    parts = [ba * s**2 / 2, g * bg * s**3 / 6, na * np.sqrt(s**3 / 3), g * ng * np.sqrt(s**5 / 20)]
    print(f"{name:22s}" + "".join(f"{v:9.2f}" for v in np.sqrt(sum(p**2 for p in parts))))
```

```text
position error [m] after    5 s     10 s     30 s     60 s    300 s
consumer                   0.15     0.75    14.37   107.50 12922.02
industrial                 0.05     0.25     4.86    36.22  4319.45
tactical                   0.01     0.06     0.59     3.04   239.88
navigation                 0.00     0.02     0.14     0.54    14.34
```

Birkaç avroluk bir sensör konumu bir dakikada 100 m kaybeder, bir araba fiyatına olan ise birkaç desimetre. İlk saniyelerde fark çok daha küçüktür. Ucuz bir IMU'nun bile köprü altında işe yaramasının nedeni budur.

**Sonsuza dek değil.** Formüller birkaç dakika geçerlidir. Konum $\delta r$ kadar yanlışsa, hesaplanan yerçekimi doğrultusu da $\delta r/R$ kadar yanlıştır ($R$ Dünya'nın yarıçapı). Hatanın ivmesi $-g \delta r/R$ olur: sarkaçtaki gibi geri çeken bir kuvvet. Yatay hata $2\pi\sqrt{R/g}=84.4$ dakikalık bir periyotla salınır; buna *Schuler periyodu* denir. Yükseklikte işaret terstir. Yukarı çıktıkça yerçekimi zayıflar; kendini fazla yüksekte sanan bir araç yerçekimini az hesaplar, yukarı ivmelendiğini sanır ve hata üstel olarak büyür. Hiçbir INS yardım almadan yüksekliği saatlerce tutamaz.

### Gürültüyü hareketsiz bir kayıttan okumak

$N_g$ ve bias'ın kararlılığı nasıl bulunur? IMU'yu birkaç saat kıpırdatmadan bırakın ve açısal hızlardan [2. bölümdeki](02-time.md) Allan sapmasını hesaplayın ([El-Sheimy vd., 2008][el-sheimy-2008]). Allan sapması, uzunluğu $\tau$ olan komşu aralıkların ortalamalarını karşılaştırır:

![Benzetilmiş bir jiroskobun Allan sapması](figures/ch25-allan.svg)

*Şekil 25.1. Benzetilmiş bir jiroskobun Allan sapması. Kesik çizgi, veriye konan beyaz gürültüdür: $N_g/\sqrt\tau$. Değeri $\tau=1$ s'de okunur. Eğrinin en alçak yeri, bir ortalamanın bias'ı ne kadar iyi bilebileceğini gösterir.*

* Beyaz gürültü ortalama aldıkça azalır: eğri $-\frac12$ eğimle iner. $\tau=1$ s'deki değer $N_g$'dir.
* Sonra bias'ın kendisi değişir ve daha uzun ortalama almak artık yardım etmez. En küçük değer *bias kararsızlığının* (bias instability) bir ölçüsüdür.

Araçta motor ve yol sensörleri titretir, her harekette ölçek hataları da ortaya çıkar. Bu yüzden filtrenin varsayması gereken gürültü, veri sayfasındaki değerin birkaç katıdır.

## 25.6 İlk duruş

(25.6) denklemlerini başlatmak için konum, hız ve duruş bilinmelidir. İlk ikisini uydular verir. Sorun üçüncüdedir.

**Roll ve pitch**, 25.2 kısmındaki gibi, araç dururken ölçülen özgül kuvvetten çıkar. $b_a$ büyüklüğünde bir ivmeölçer bias'ı bunları $b_a/g$ kadar eğer.

**Heading** zordur. Jiroskoplar Dünya'nın dönme ekseninin doğrultusunu gösterebilir: dönmenin kuzeye doğru bileşeni, örnekteki enlemde saatte yaklaşık 11°'dir. Ama saatte 20°'lik bir bias bundan büyüktür. *Gyrocompassing* yalnız navigasyon sınıfı sensörlerle yapılabilir. Ötekilerin hepsinde heading hareketten bulunmalıdır: aracın Dünya'ya bağlı eksenlerde hangi yöne ivmelendiğini uydular, gövde eksenlerinde hangi yöne ivmelendiğini IMU söyler.

Hızın doğrultusunu heading saymak kolay olurdu. Ama geri geri giden bir araba, akıntıdaki bir tekne ya da açılı takılmış bir IMU o zaman yanlış bir duruşla başlardı. Hiçbir varsayım gerektirmeyen bir yöntem daha iyidir. Dönmeyen ve 0 anında Dünya'ya bağlı eksenlerle çakışan eksenler kullanalım. Bu eksenlerde (25.6) denkleminin bir kez integralini alalım:

```math
\boldsymbol\alpha(t)=\mathbf C_0\,\boldsymbol\beta(t),\qquad
\boldsymbol\alpha(t)=\mathbf v(t)-\mathbf v(0)-\int_0^t\mathbf g\,ds,\qquad
\boldsymbol\beta(t)=\int_0^t\mathbf R(s)\,\mathbf f(s)\,ds . \tag{25.10}
```

* $\boldsymbol\alpha$, hızın değişiminden Dünya'nın çekiminin payı çıkarılınca kalandır. Uydulardan ve bir formülden gelir.
* $\boldsymbol\beta$, aynı büyüklüğün IMU'dan bulunan hâlidir ve 0 anındaki gövde eksenlerindedir. Gövdenin o andan beri dönmesi olan $\mathbf R(s)$ jiroskoplardan gelir.
* $\mathbf C_0$ başlangıçtaki duruştur, tek bilinmeyen odur.

Her epok bir vektör çifti verir. Bütün $\boldsymbol\beta_k$ vektörlerini olabildiğince iyi biçimde $\boldsymbol\alpha_k$ vektörlerine çeviren dönmeyi arıyoruz:

```math
\sum_kw_k\left|\boldsymbol\alpha_k-\mathbf C_0\boldsymbol\beta_k\right|^2\to\min . \tag{25.11}
```

[Wahba (1965)][wahba-1965] bu problemi uyduların duruşu için ortaya koydu, [Wu ve Pan (2013)][wu-pan-2013] hareket eden bir araca uyguladı. Çözüm tek bir tekil değer ayrışımıdır: $\sum w_k\boldsymbol\alpha_k\boldsymbol\beta_k^\top=\mathbf U\mathbf D\mathbf V^\top$ ise $\mathbf C_0=\mathbf U \mathrm{diag}(1,1,\det\mathbf U\det\mathbf V) \mathbf V^\top$ olur.

Araç duruyorsa ya da sabit hızla dümdüz gidiyorsa bütün $\boldsymbol\alpha_k$ vektörleri yukarı bakar ve düşey etrafındaki dönme bilinmez kalır. **İvme yoksa heading de yoktur.** Trafik ışığında bir kalkış, heading'i yaklaşık bir derece doğrulukla bulmaya yeter.

## 25.7 Hataların filtresi

Şimdi ikisini birleştiriyoruz. (25.6) ile hesaplanan yörünge doğrusal değildir, ama *hataları* küçüktür ve küçük hatalar doğrusal denklemlere uyar. Bu yüzden filtre yörüngeyi değil, yörüngenin hatalarını kestirir. Buna **hata durumu filtresi** (error state filter) denir. Durumlar şunlardır:

```math
\mathbf x=\begin{pmatrix}\boldsymbol\psi&\delta\mathbf v&\delta\mathbf r&\delta\mathbf b_g&\delta\mathbf b_a\end{pmatrix}^\top , \tag{25.12}
```

15 sayı: küçük bir dönme olarak duruş hatası, $\mathbf C_{\text{gerçek}}=(\mathbf I+[\boldsymbol\psi\times]) \mathbf C$, hız ve konum hataları, bir de bias'ların hataları. Bunlar zamanla şöyle değişir:

```math
\begin{aligned}
\dot{\boldsymbol\psi}&=-\boldsymbol\omega_E\times\boldsymbol\psi-\mathbf C\,\delta\mathbf b_g+\text{gürültü}\\
\delta\dot{\mathbf v}&=-(\mathbf C\mathbf f)\times\boldsymbol\psi-\mathbf C\,\delta\mathbf b_a-2\,\boldsymbol\omega_E\times\delta\mathbf v+\mathbf G\,\delta\mathbf r+\text{gürültü}\\
\delta\dot{\mathbf r}&=\delta\mathbf v .
\end{aligned} \tag{25.13}
```

$\mathbf G$, yerçekiminin konumla değişmesidir ve Schuler periyodunun kaynağıdır. Bias'lar birinci dereceden Gauss-Markov süreçleridir, denklem (5.15). En önemli terim ikinci satırın ilk terimidir, çünkü duruşu hıza bağlar:

> Yanlış duruş, özgül kuvveti yanlış yöne çevirir ve hız sapar. Uydular hızın yanlış olduğunu fark eder, filtrenin kovaryansları da buradan geriye, duruşa götürür.

Böylece hiçbir uydu duruşu ölçmediği hâlde duruş bulunur. Eğim her zaman görünür, çünkü yerçekimi hep etkir. Yanlış heading ise yalnız *yatay* ivmeleri çevirir. Araç dümdüz gittikçe heading hatası yavaş yavaş ve fark edilmeden büyür. İlk virajda görünür hâle gelir ve düzeltilir.

**Ölçü.** Uydular IMU'nun değil, antenin konumunu verir. $\boldsymbol\ell$, gövde eksenlerinde IMU'dan antene giden vektör, yani **lever arm** ise:

```math
\begin{aligned}
\mathbf r_A&=\mathbf r+\mathbf C\,\boldsymbol\ell\\
\mathbf y-\hat{\mathbf y}&=\mathbf r_{\text{GNSS}}-\mathbf r-\mathbf C\boldsymbol\ell
=\begin{pmatrix}-[(\mathbf C\boldsymbol\ell)\times]&\mathbf 0&\mathbf I&\mathbf 0&\mathbf 0\end{pmatrix}\mathbf x+\boldsymbol\varepsilon .
\end{aligned} \tag{25.14}
```

Yanlış girilen lever arm, araçla birlikte dönen sistematik bir hatadır. Bir santimetre doğrulukla ölçülmelidir. Ölçülmediyse virajlı bir sürüş bunu ele verir (alıştırma 25.6). Antenin hızı $\mathbf v+\mathbf C(\boldsymbol\omega\times\boldsymbol\ell)$ olur: IMU'dan 1 m uzaktaki anten virajda başka bir hızla hareket eder, saniyede 30° dönerken fark 0.5 m/s'dir.

Her ölçüden sonra kestirilen hatalar yörüngeden çıkarılır ve filtrede sıfırlanır. Bir sonraki adım düzeltilmiş yörüngeden başlar. Böylece hatalar küçük, doğrusal denklemler de geçerli kalır.

### Düzlemde filtre

Aşağıdaki program bütün fikri iki boyutta gösteriyor: düzlemde giden bir araç, bir jiroskop, iki ivmeölçer ve her saniye 5 cm gürültülü bir GNSS konumu. Araç 10 saniye sonra kalkıyor, önce dümdüz, 60. saniyeden sonra virajlı gidiyor. Baştaki heading 5° yanlış, kaba bir hizalamadan sonraki gibi.

```python
rng = np.random.default_rng(3)
dt, n = 0.1, 3000                                                                # five minutes
t = np.arange(n + 1) * dt
speed = 12 * np.clip((t - 10) / 10, 0, 1)
heading = np.radians(30) + np.radians(80) * np.sin(2 * np.pi * np.clip(t - 60, 0, None) / 60)
ahead = lambda h: np.array([np.sin(h), np.cos(h)])                               # unit vectors, components east and north
right = lambda h: np.array([np.cos(h), -np.sin(h)])
v = speed * ahead(heading)
r = np.cumsum(np.column_stack([np.zeros(2), 0.5 * (v[:, 1:] + v[:, :-1]) * dt]), axis=1)
a = np.gradient(v, dt, axis=1)
bias = np.array([np.radians(150) / 3600, 0.03, -0.04])                           # gyroscope [rad/s], accelerometers [m/s^2]
noise_g, noise_a = np.radians(0.6) / 60, 0.1 / 60                                 # random walks of the class "industrial"
gyro = np.gradient(heading, dt) + bias[0] + rng.normal(size=n + 1) * noise_g / np.sqrt(dt)
force = np.array([np.sum(a * ahead(heading), 0) + bias[1], np.sum(a * right(heading), 0) + bias[2]]) + rng.normal(size=(2, n + 1)) * noise_a / np.sqrt(dt)
gnss = r + rng.normal(size=r.shape) * 0.05


def navigate(visible, start=35, sigma=5):
    """Errors in x: heading, velocity (2), position (2), biases (3).  Heading at the beginning and its standard deviation [deg]."""
    h, vel, pos, b = np.radians(start), np.zeros(2), gnss[:, 0].copy(), np.zeros(3)
    Q = np.diag([np.radians(sigma), 0.1, 0.1, 0.05, 0.05, np.radians(500) / 3600, 0.05, 0.05]) ** 2
    log = []
    for k in range(n):
        ff, fr = 0.5 * (force[:, k] + force[:, k + 1]) - b[1:]                      # forward and right
        middle = h + 0.5 * dt * (gyro[k] - b[0])
        acc = ahead(middle) * ff + right(middle) * fr
        h, pos, vel = h + dt * (0.5 * (gyro[k] + gyro[k + 1]) - b[0]), pos + dt * vel + 0.5 * dt**2 * acc, vel + dt * acc
        Phi = np.eye(8)                                                          # (25.13)
        Phi[1:3, 0] = dt * (right(middle) * ff - ahead(middle) * fr)
        Phi[3:5, 1:3] = dt * np.eye(2)
        Phi[0, 5], Phi[1:3, 6], Phi[1:3, 7] = -dt, -dt * ahead(middle), -dt * right(middle)
        Q = Phi @ Q @ Phi.T + np.diag([noise_g**2, noise_a**2, noise_a**2, 0, 0, 0, 0, 0]) * dt
        if (k + 1) % 10 == 0 and visible(t[k + 1]):
            A = np.zeros((2, 8))
            A[:, 3:5] = np.eye(2)
            K = Q @ A.T @ np.linalg.inv(A @ Q @ A.T + 0.05**2 * np.eye(2))
            x = K @ (gnss[:, k + 1] - pos)
            h, vel, pos, b = h + x[0], vel + x[1:3], pos + x[3:5], b + x[5:]         # take the errors out of the trajectory
            Q = (np.eye(8) - K @ A) @ Q
        log.append([h - heading[k + 1], np.sqrt(Q[0, 0]), np.linalg.norm(pos - r[:, k + 1]), np.sqrt(Q[3, 3] + Q[4, 4]), *b])
    return np.array(log)


log = navigate(lambda s: True)
for s in (10, 15, 20, 60, 120, 300):
    e = log[10 * s - 1]
    print(f"after {s:3d} s: heading wrong by {np.degrees(e[0]):6.2f} deg (standard deviation {np.degrees(e[1]):5.2f}), position by {e[2]:.3f} m ({e[3]:.3f})")
print("biases found: %.0f deg/h, %.3f and %.3f m/s^2" % (np.degrees(log[-1, 4]) * 3600, log[-1, 5], log[-1, 6]))
log = navigate(lambda s: not 200 < s <= 260)
print("no satellites from 200 to 260 s; position error after 10, 30, 60 s:", ", ".join(f"{log[10 * (200 + s) - 1, 2]:.2f} m ({log[10 * (200 + s) - 1, 3]:.2f})" for s in (10, 30, 60)))
```

```text
after  10 s: heading wrong by   5.63 deg (standard deviation  5.12), position by 0.030 m (0.054)
after  15 s: heading wrong by   0.03 deg (standard deviation  0.61), position by 0.018 m (0.054)
after  20 s: heading wrong by  -0.27 deg (standard deviation  0.47), position by 0.051 m (0.050)
after  60 s: heading wrong by  -1.10 deg (standard deviation  1.36), position by 0.029 m (0.035)
after 120 s: heading wrong by   0.00 deg (standard deviation  0.05), position by 0.040 m (0.038)
after 300 s: heading wrong by  -0.05 deg (standard deviation  0.05), position by 0.064 m (0.038)
biases found: 152 deg/h, 0.030 and -0.040 m/s^2
no satellites from 200 to 260 s; position error after 10, 30, 60 s: 0.12 m (0.12), 0.13 m (0.56), 0.23 m (1.10)
```

![Örnekte heading ve konum hatası](figures/ch25-plane.svg)

*Şekil 25.2. Örnek. Üstte: heading hatası ve standart sapması. Altta: 200 ile 260 s arasında uydular yokken konum hatası.*

Çıktıyı yukarıdan aşağıya okuyalım.

* Araç durduğu sürece heading iyileşmez. Duran araç heading'ini bilemez.
* Kalkıştan beş saniye sonra heading yaklaşık yarım derece doğrulukla bilinir.
* Araç dümdüz giderken, 20 ile 60 s arasında, belirsizlik *büyür*: jiroskobun bias'ı henüz bilinmiyordur. Virajlarda 0.05°'ye iner.
* Bias'lar bulunur, saatte 150°'lik jiroskop bias'ı da.
* Uydusuz geçen bir dakikadan sonra filtre 1.1 m hata bekler. Bu denemede hata yalnız 0.2 m; başka rastgele sayılar 2 m'ye kadar çıkar. 25.5 kısmındaki tablo bu sınıf için onlarca metre veriyordu. Düzlemde eğim yoktur, hatanın en büyük kısmı ise eğimden gelir. Gerçek bir araçta sonuç daha kötüdür.

Tek bir deneme hiçbir şey kanıtlamaz. Hesap 30 farklı rastgele sayı dizisiyle yinelendiğinde, kesintinin sonundaki konum hatası ortalama olarak (RMS) filtrenin bildirdiği standart sapmanın 0.97 katıdır. Bu oranın 1 olması gerekir; demek ki filtre dürüsttür.

**Kötü bir başlangıç yalnız başlangıcı bozmaz.** Aynısını `start=0, sigma=40` ile yineleyin; heading başta 30° yanlış olsun. Virajlar bunu çabucak düzeltir ve hiçbir şey kuşkulu görünmez. Ama üç dakikadan uzun bir süre sonraki kesintide hatalar artık bildirilenin 3.3 katıdır. İki şey olmuştur. (25.13) denklemleri küçük hatalar için geçerlidir ve 30° küçük değildir. Ayrıca $\boldsymbol\Phi$ matrisi kestirilen bias'larla hesaplanır. Bias'lar değişince filtre birbirine uymayan denklemleri birleştirir ve onlardan var olmayan bir bilgi çıkarır: araç dururken heading'in standart sapması 40°'den 30°'nin altına düşer. Sonraki ölçüler bu sahte kesinliği geri alamaz. Bu yüzden ilk duruş, başlangıç değeri istemeyen bir yöntemden gelmelidir (25.6 kısmı) ve filtre ancak ondan sonra başlamalıdır.

## 25.8 Gevşek mi, sıkı mı?

Yukarıdaki filtre *konumları* kullanıyor. Buna **gevşek bağlı** çözüm (loose coupling) denir: bir GNSS programı konumları hesaplar, ikinci bir filtre onları IMU ile birleştirir. Basittir ve her alıcıyla çalışır. Ama zayıf yanları var:

* Üç uyduyla konum hesaplanamaz, o üç ölçü boşa gider.
* GNSS programı IMU'dan habersizdir. Her köprüden sonra ambiguity'leri yeniden arar.
* Yansıyan sinyaller yüzünden yanlış olan bir konum, öteki konumlardan farksız görünür.

**Sıkı bağlı** çözümde (tight coupling) tek bir filtre vardır ve o *ölçüleri* işler. 18.8 kısmındaki kinematik bazı hatırlayın: durumları konum, saat, ambiguity'ler ve atmosferdir; anten her yerde olabileceği için konum her epokta bütünüyle bilinmez sayılır. Değiştirilen tam olarak bu varsayımdır. Durumlara (25.12)'nin öteki 12 hatası eklenir ve konumu epoktan epoka IMU öngörür. Filtrenin geri kalanı olduğu gibi kalır ([Petovello, 2003][petovello-2003]).

![Gevşek ve sıkı bağlı çözüm](figures/ch25-coupling.svg)

*Şekil 25.3. Gevşek bağlı (üstte) ve sıkı bağlı çözüm (altta).*

Ne kazanırız?

**Daha az uydu yeter.** İki uydu konum veremez. Ama ortak bir saat hatası taşıyan iki faz ölçüsü, konumu bir doğrultuda milimetre düzeyinde söyler ve filtre bunu kullanır.

**Ambiguity'ler daha çabuk bulunur.** 17. bölümde tam sayılar kod ölçülerinden ve geometriden bulunmuştu. Zaten birkaç desimetre doğrulukla bilinen bir konum, kodlardan daha değerlidir. Program, tek bir epoktan bulunan tam sayıların doğru olma olasılığını (17.25) hesaplıyor:

```python
from pygnsslab.positioning.lambda_ar import bootstrap_success_rate

az, el = np.radians([40, 110, 200, 290, 330, 160]), np.radians([65, 35, 40, 30, 55, 25])
u = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])     # directions to the satellites: east, north, up
lam, sp, sl = [0.1903, 0.2442], 0.6, 0.004                                            # L1 and L2; code and phase between rover and base


def success(n, frequencies, prior):
    """n satellites; the position was already known to `prior` metres."""
    m = 4 + frequencies * (n - 1)                                                    # position, clock, ambiguities relative to the first satellite
    M = np.diag([1 / prior**2] * 3 + [0.0] * (m - 3))                                 # normal equations
    for j in range(frequencies):
        for s in range(n):
            row = np.append(-u[s], [1.0] + [0.0] * (m - 4))
            M += np.outer(row, row) / sp**2
            if s:
                row[3 + j * (n - 1) + s] = lam[j]
            M += np.outer(row, row) / sl**2
    return bootstrap_success_rate(np.linalg.inv(M)[4:, 4:])


print("position known to              100 m    0.5 m    0.2 m   0.05 m")
for frequencies in (2, 1):
    for n in (6, 5, 4):
        print(f"frequencies {frequencies}, satellites {n}  " + "".join(f"{100 * success(n, frequencies, p):7.1f} %" for p in (100.0, 0.5, 0.2, 0.05)))
```

```text
position known to              100 m    0.5 m    0.2 m   0.05 m
frequencies 2, satellites 6    100.0 %  100.0 %  100.0 %  100.0 %
frequencies 2, satellites 5     99.9 %  100.0 %  100.0 %  100.0 %
frequencies 2, satellites 4     83.5 %   96.5 %   99.9 %  100.0 %
frequencies 1, satellites 6     21.0 %   52.4 %   86.6 %  100.0 %
frequencies 1, satellites 5      2.6 %   13.0 %   46.8 %   99.8 %
frequencies 1, satellites 4      0.2 %    1.4 %   10.0 %   91.2 %
```

100 m ile konum neredeyse bilinmiyor demektir, IMU'suz durumdaki gibi. İki frekansla ve çok uyduyla kazanılacak pek bir şey yoktur. Dört uyduyla ya da tek frekansla ise tam sayıların bulunup bulunamayacağını öngörü belirler. İyi bir IMU, uydular kaybolduktan beş saniye sonra konumu hâlâ bir desimetre doğrulukla bilir (25.5 kısmı).

**Yanlış ölçüler göze batar.** Her ölçü öngörüyle karşılaştırılabilir. $\mathbf d$, bütün ölçülerle öngörüleri arasındaki fark, $\mathbf D$ de onun kovaryansı (5.18) olsun; alıcı saati burada bilinmeyen sayılır. 14.6 kısmındaki gibi, standartlaştırılmış değer

```math
w_i=\frac{(\mathbf D^{-1}\mathbf d)_i}{\sqrt{(\mathbf D^{-1})_{ii}}} \tag{25.15}
```

$i$ ölçüsünün öngörüyle *ve* ötekilerin hepsiyle ne kadar kötü uyuştuğunu gösterir. En kötüsü çıkarılır, test yinelenir. IMU olmadan böyle bir test, bilinmeyenlerden çok uydu gerektirir. IMU ile tek bir uydu çiftiyle bile çalışır.

Bunun bir tehlikesi vardır. Yanlış olan *öngörü* ise bütün iyi ölçüler onunla çelişir. Bu durumda onları reddeden filtre sonsuza dek yanlış kalır. Bu yüzden testin bir çıkış yolu olmalıdır: fazların çoğu öngörüyle çelişiyorsa yanlış olan öngörüdür ve ağırlığını yitirmelidir.

**Bedeli.** İki program, iki sensör hakkında her şeyi bilen tek bir program olmuştur. Yanlış bir tam sayı artık daha tehlikelidir. Duruşu ve bias'ları da peşinden sürükler, bir sonraki öngörü de yanlış konumu doğrular. Bu yüzden filtre tam sayıları ancak bir süre kendilerini kanıtladıktan sonra benimsemelidir.

Üçüncü bir basamak daha vardır: IMU'nun, sinyalleri izlemesinde alıcıya da yardım ettiği *derin bağlı* çözüm (deep coupling). Bu ancak alıcının içinde yapılabilir.

## 25.9 Araç hakkında başka ne biliyoruz

**Durur.** Trafik ışığında hız tam olarak sıfırdır. Bunu ivmeölçerlerle jiroskoplar kendileri gösterir: araç dururken değerleri çok daha az saçılır. Bu *sıfır hız güncellemesi* (zero velocity update) bedavadır ve jiroskop bias'ını da verir, çünkü duran jiroskoplar yalnız bias'ı ve Dünya'nın dönmesini gösterir. Dikkat: düzgün bir otoyolda ya da gemide IMU neredeyse duruyormuş gibi sakin olabilir.

**Uçmaz.** Bir araba kendi eksenlerine göre ne yana ne de yukarı gider ([Dissanayake vd., 2001][dissanayake-2001]). $\mathbf v^{\text{body}}=\mathbf C^\top\mathbf v$ ile:

```math
v^{\text{body}}_2\approx0,\qquad v^{\text{body}}_3\approx0 . \tag{25.16}
```

Bu iki denklem her saniye, tünelde bile elimizdedir. Hızın doğrultusunu sabitlerler; geriye yalnız büyüklüğü sapabilir. Yarar mı zarar mı getireceklerini iki ayrıntı belirler:

* *Arka aksın* ortası için geçerlidirler. Arabanın önü virajda yana savrulur. Bu yüzden IMU'dan arka aksa giden vektör gerekir.
* IMU hiçbir zaman hareket yönüne tam paralel takılmaz. Bir derece, 12 m/s hızda yana doğru 0.2 m/s eder. İki montaj açısı ek durumlar olarak kestirilmelidir.

Kaygan yolda ya da teknede (25.16) yanlıştır. Bunu açmak kullanıcıya düşer, program bilemez.

## 25.10 Sonradan her şey daha kolay

Sonuç sürüş sırasında gerekmiyorsa, [5. bölümdeki](05-kalman-filter.md) smoother sonraki epokları da kullanır. IMU'da kazanç bu kitaptaki her yöntemden büyüktür. Kesintide ileri filtre iyi başlar ve gittikçe kötüleşir. Smoother ise iki ucu da bilir. Hatası ortada en büyüktür, iki uçta kaybolur. $t^2$ ile ya da daha hızlı büyüyen bir hatada, yarı uzunluk en fazla dörtte bir hata demektir; üstelik bias'lar da daha iyi bilinir.

Hata durumu filtresinde durumlar her ölçüden sonra sıfırlanır, bu yüzden smoother *düzeltmeler* üzerinde çalışır. $k$'den $k+1$'e giden adımın geçiş matrisi $\boldsymbol\Phi$ ve orada uygulanan düzeltme $\hat{\mathbf x}_{k+1}$ ile

```math
\hat{\mathbf x}^s_k=\mathbf Q_k\boldsymbol\Phi^\top(\mathbf Q_{k+1}^-)^{-1}\left(\hat{\mathbf x}_{k+1}+\hat{\mathbf x}_{k+1}^s\right) \tag{25.17}
```

$k$ epokunda yörüngeye eklenmesi gereken miktardır. Bu, öngörülen durumu sıfır olan (5.30) denklemidir.

## 25.11 Uygulamada ne verir

Deponun `gnss_ins` çalışmasında gerçek veriyle yapılmış iki sınama var. Birincisi Austin'de 83 dakikalık bir sürüş (TEX-CUP, [Narula vd., 2020][narula-2020]): base istasyonu en fazla 3 km uzakta, araçta iki ataletsel sensör var, biri *industrial* sınıfından, öteki *consumer* sınıfından ucuz bir sensör. Yazılımın ayarları bu sürüşle seçildi. pygnsslab ile ölçülen sonuçlar, saniyede bir olmak üzere 4957 konum, hepsi yumuşatılmış:

| | 10 cm içinde (3B) | 1 m içinde | en büyük yatay hata |
|---|---:|---:|---:|
| uydular ve base istasyonu, IMU yok | %64 | %82 | 1488 m |
| aynısı, industrial IMU, gevşek bağlı | %76 | %92 | 3.4 m |
| aynısı, industrial IMU, sıkı bağlı | %92 | %100 | 0.5 m |
| aynısı, consumer IMU, sıkı bağlı | %82 | %99 | 0.7 m |
| base istasyonu olmadan uydular (PPP), IMU yok | %11 | %72 | 23 m |
| aynısı, industrial IMU, sıkı bağlı | %41 | %100 | 0.5 m |

* IMU büyük hataları ortadan kaldırır. Bunda sensörün ne kadar iyi olduğu pek önemli değildir.
* Sıkı bağlı çözüm emeğe değer. Yüksek binaların arasında hemen her zaman birkaç uydu görünür ve onları yalnız sıkı bağlı çözüm kullanabilir.
* Referansın da hataları vardır. Epokların dörtte üçünde 3 cm'den iyi bilinir; orada üçüncü satırdaki konumların %99'u 10 cm içindedir.

İkinci bir deneyde her iki dakikada bir, 60 saniye boyunca bütün ölçüler çıkarıldı.

![60 saniyelik kesintilerde hata](figures/ch25-gaps.svg)

*Şekil 25.4. pygnsslab ile ölçüldü: 60 s'lik 17 yapay kesintide yatay hata (medyan), sıkı bağlı çözüm. Araba bu sürede 340 m yol aldı. Eğrilerdeki basamaklar, araba ışıkta durunca oluşur: durmak hızı ve konumu düzeltir.*

Eğriler bu bölümün teorisini gösteriyor. Filtrenin hatası zamandan daha hızlı büyür. Araç kısıtı yaklaşık on saniye sonra yardım etmeye başlar. Smoother'ın hatası ortaya yakın yerde en büyüktür.

Ayarlar burada gösterilen sürüşle seçildiği için bu sayılar iyimserdir. Bu yüzden ikinci sınama daha önemlidir: açık bir veri setinden ([Suzuki, PPC-Dataset](https://github.com/taroz/PPC-Dataset)) Tokyo ve Nagoya'da altı sürüş, ayarlara hiç dokunmadan işlendi. 46 km, 11 746 konum, *industrial* sınıfından bir IMU, hepsi yumuşatılmış:

| | 10 cm içinde (3B) | 1 m içinde | fixed ambiguity |
|---|---:|---:|---:|
| Tokyo, base istasyonu en fazla 5.7 km uzakta, IMU yok | %45 | %72 | %50 |
| aynısı, IMU ile, sıkı bağlı | %74 | %97 | %79 |
| Nagoya, base istasyonu 7 ila 10 km uzakta, IMU yok | %3 | %58 | %5 |
| aynısı, IMU ile, sıkı bağlı | %6 | %65 | %11 |

* Tokyo'daki kazanç Austin'deki gibidir.
* Nagoya'da ambiguity'ler nadiren bulunur. 7 ila 10 km üzerinde iyonosfer daha az bilinir (18.9 kısmı) ve binaların arasında yeterince uzun süre görünür kalan uydu azdır. Tam sayılar olmayınca konum kod ölçülerine dayanır. IMU yörüngeyi pürüzsüz yapar ve boşlukları kapatır, ama kalan birkaç uydunun birlikte yanlış olduğunu anlayamaz: bir sürüşte yükseklik beş dakika boyunca 3 ila 4 m yanlıştı, filtre ise 0.2 m standart sapma bildiriyordu. En olası neden yansıyan sinyallerdir.
* Tek neden veri değildir. Başka bir açık program olan RTKLIB-EX, yazarlarının bu sürüşler için hazırladığı ayarlarla, Nagoya'da IMU olmadan epoch'ların %87'sinde ambiguity'leri çözer ([karşılaştırma](../../studies/other_software/README.md)). Araçtaki alıcının saniyedeki beş epoch'unun hepsini ve daha çok frekansı kullanır, zayıf sinyalleri dışarıda bırakır. Buradaki gibi saniyede bir epoch'la bu oran %58'dir.

> IMU aracın nasıl hareket ettiğini bilir. Nerede olduğunu yalnız uydular söyleyebilir.

Veri, açıklamalar üzerine de bir ders verdi. IMU'nun eksenleri, üç sürüşün lever arm'ı ve referanstaki hızların ait olduğu nokta yanlış anlatılmıştı. Üç hata da bu bölümün araçlarıyla bulundu: araç dururken ölçülen özgül kuvvet, virajlardaki açısal hızlar ve antenin savrulması (alıştırma 25.6).

## 25.12 Sık yapılan hatalar

* **Eksenler ve işaretler.** Her üretici kendi eksenlerini seçer. Bu bölümdeki üçüncü ivmeölçer araç dururken $-9.8$ m/s² göstermelidir. $+9.8$ gösteriyorsa eksenler yukarı bakıyordur. Sağa virajda üçüncü jiroskop artı olmalıdır.
* **İki saat.** IMU kaydı çoğu zaman UTC, uydular GPS zamanı kullanır; aradaki 18 saniye her sonucu işe yaramaz hâle getirir. 10 ms bile 12 m/s hızda 12 cm eder.
* **Yanlış noktaya ölçülmüş lever arm**, örneğin antenin alt kenarına, ya da yanlış işaretle girilmiş olanı.
* **Gürültüyü veri sayfasından almak.** O zaman filtre IMU'ya fazla güvenir ve iyi uyduları reddeder.
* **Aracın başka bir noktasına ait bir referansla karşılaştırmak.** Fark araçla birlikte döner ve duruş hatası gibi görünür.
* **Duruşu, sabit kısmı çıkarmadan referansla farkına göre değerlendirmek.** İki sensör hiçbir zaman paralel takılmaz.
* **Araç kısıtını araba olmayan bir şeyde kullanmak.**
* **IMU'lu bir filtreye, yörüngesi pürüzsüz diye "doğru" demek.** Yörünge her zaman pürüzsüzdür, yanlış olduğunda da.

## Özet

* IMU ivmeyi değil, açısal hızı ve özgül kuvveti (25.1) ölçer. Yerçekimi bir modelden, doğru yönde eklenmelidir.
* Duruş, açısal hızların integraliyle bulunur; dönmelerin sırası önemli olduğu için bir düzeltme gerekir (25.5). Hız ve konum (25.6) ile elde edilir.
* Hatalar $t^2$ (ivmeölçer bias'ı) ve $t^3$ (jiroskop bias'ı) ile büyür. Ucuz bir IMU saniyelerce, pahalı bir IMU dakikalarca iş görür.
* Roll ve pitch'i yerçekimi verir. Heading için yatay düzlemde ivme gerekir: (25.10) ve (25.11).
* Filtre, yörüngenin hatalarını kestirir (25.12). Uydular duruşu ve bias'ları kovaryanslar üzerinden düzeltir (25.13).
* Gevşek bağlı çözüm konumları kullanır. Sıkı bağlı çözüm ölçüleri kullanır: tek tek uydulardan yararlanır, ambiguity'leri daha çabuk bulur ve yanlış ölçüleri tanır (25.15).
* Duran bir araç ve bir arabanın tekerlekleri ek denklemler verir.
* Smoother, kesintilerdeki hatanın büyük kısmını giderir (25.17).

## Alıştırmalar

**25.1** Bir IMU hareketsiz duruyor. $\mathbf f=(0.17, 0.51, -9.79)$ m/s² (ileri, sağ, aşağı) gösteriyor. Roll ve pitch'i hesaplayın. İvmeölçerlerin bias'ı 1 mg ise bunların hatası ne kadardır?

**25.2** Bir tren 41° enleminde 80 m/s ile kuzeye gidiyor. (25.6)'daki Coriolis terimi ne kadar büyüktür ve hangi yönde etkir? Unutulsaydı 60 s'de ne kadar konum hatası oluşurdu?

**25.3** (25.9)'u türetin. İpucu: $s$ anındaki kısa $ds$ süresinde gürültü, hızı (ya da açıyı) varyansı $N^2ds$ olan rastgele bir değer kadar değiştirir. Bu değişimin $t$ anındaki konuma katkısı nedir?

**25.4** Bir tünel 1 km uzunluğunda ve araba içinden 20 m/s ile geçiyor. 25.5 kısmındaki formülleri kullanın. Başka hiçbir bilgi olmadan tünelden 2 m'den küçük hatayla çıkmak için hangi sınıf sensör gerekir? Veriler sonradan yumuşatılırsa 3 m için hangisi yeter? O zaman her yönün kesintinin yarısını aşması gerektiğini varsayın.

**25.5** Bir araç 15 m/s ile dümdüz gidiyor ve filtredeki heading 1° yanlış. (a) Uydular bunu neden fark etmez? (b) Araç üç saniye boyunca 2 m/s² ile fren yapıyor. Sonunda hareket yönüne dik hız hatası ne kadardır? Doppler ölçülerinden bulunan, 3 cm/s doğruluğundaki bir hızla görülebilir mi?

**25.6** Lever arm ileri yönde 10 cm kısa girilmiş. Araç kuzeye giderken ve doğuya giderken IMU'nun hesaplanan konumu ne kadar ve hangi yönde yanlıştır? Araç dönerken filtre ne fark eder ve bundan ne kestirilebilir?

**25.7** (bilgisayar) 25.7 kısmındaki programda araç virajsız gitsin. Heading'e ve bias'lara ne olur? Uydusuz 60 s'den sonra konum hatası ne kadardır?

**25.8** (bilgisayar) Programa smoother'ı (25.17) ekleyin. Kesintideki en büyük hatayı filtreninkiyle karşılaştırın.

## Nerede kullanılıyor

* `io/imu.py`: `read_imu` bir tabloyu okur ve eksenlerini ileri, sağ, aşağı yönlerine çevirir (`axes="y -x z"`).
* `inertial/strapdown.py`: `increments` 25.3 ve 25.4 kısımlarındaki coning ve sculling düzeltmelerini, `advance` (25.6)'nın bir adımını, `gravity` $J_2$'li formülü içerir.
* `inertial/sensors.py`: `GRADES` 25.5 kısmındaki sınıfları, `allan_deviation` şekil 25.1'deki eğriyi içerir.
* `inertial/alignment.py`: `align` (25.11)'i çözer.
* `inertial/navigator.py`: geçiş matrisi (25.13), (25.14) ve (25.16) denklemleri ve duran aracın denklemleri.
* `inertial/coupled.py`: `gnss_ins`, smoother'lı (25.17) gevşek bağlı çözüm. Öngörüden fazla ayrılan konumlar daha küçük ağırlık alır.
* `inertial/tight.py`: `InertialMotion`, sıkı bağlı çözüm. Hesap motorlarına `relative(..., motion=...)` ya da `ppp(..., motion=...)` olarak verilir. (25.15) testinin sınırı 4.5'tir. Filtre, tam sayılar 10 saniye boyunca fixed kaldıktan sonra onlarla devam eder.
* `pipeline.ins_files` ve `pygnsslab ins` komutu, dosyalardan yörüngeye kadar her şeyi yapar.

## Okuma önerileri

* [Groves (2013)][groves-2013], uyduların ataletsel ve başka sensörlerle birleştirilmesi üzerine kapsamlı ders kitabı.
* [Farrell ve Barth (1999)][farrell-barth-1999], hata denklemlerinin türetilişi.
* [Savage (1998a)][savage-1998a] ve [Savage (1998b)][savage-1998b], araca sabitlenmiş sensörlerin ölçülerinden duruş, hız ve konum.
* [Petovello (2003)][petovello-2003], tam sayı ambiguity'li bir sıkı bağlı çözüm, bütün ayrıntılarıyla.
* [El-Sheimy vd. (2008)][el-sheimy-2008], ataletsel sensörlerin Allan sapması.

[dissanayake-2001]: appendix-e-bibliography.md#dissanayake-2001
[el-sheimy-2008]: appendix-e-bibliography.md#el-sheimy-2008
[farrell-barth-1999]: appendix-e-bibliography.md#farrell-barth-1999
[groves-2013]: appendix-e-bibliography.md#groves-2013
[narula-2020]: appendix-e-bibliography.md#narula-2020
[petovello-2003]: appendix-e-bibliography.md#petovello-2003
[savage-1998a]: appendix-e-bibliography.md#savage-1998a
[savage-1998b]: appendix-e-bibliography.md#savage-1998b
[wahba-1965]: appendix-e-bibliography.md#wahba-1965
[wu-pan-2013]: appendix-e-bibliography.md#wu-pan-2013
