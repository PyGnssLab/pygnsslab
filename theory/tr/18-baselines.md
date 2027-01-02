# 18. Bazlar

İki alıcı aynı uyduları aynı anda gözlüyor. Bunlardan biri, **base**, koordinatları bilinen bir noktada duruyor. Ötekinin, yani **rover**'ın
koordinatlarını birkaç milimetre doğrulukla, saniyeler içinde ve uyduların kendi yayınladığı yörüngelerden başka hiçbir şey kullanmadan nasıl buluruz?
Cevap çıkarma işlemidir: Hataların çoğu iki alıcıda ortaktır ve fark alınca yok olur. Bu bölümde neyin yok olduğunu, neyin kaldığını ve kalanın
**baz** (baseline) uzadıkça nasıl büyüdüğünü türetiyoruz; baz, base'den rover'a giden vektördür. Bunun için gözlem denklemleri
([8. bölüm](08-observation-equations.md)), saatin elimine edilmesi ([4. bölüm](04-least-squares.md)), filtre
([5. bölüm](05-kalman-filter.md)) ve tam sayılar ([17. bölüm](17-integer-ambiguities.md)) gerekiyor.

## 18.1 Temel fikir: ortak olanı çıkarmak

Valizinizin bir arkadaşınızınkinden ne kadar ağır olduğunu bilmek istiyorsunuz, ama havaalanındaki tartı 3 kg fazla gösteriyor. İki valizi de
tartarsınız. Sonuçların ikisi de yanlıştır, ama farkları doğrudur. Tartının hatalı olduğunu bilmeniz bile gerekmez.

$r$ alıcısının $s$ uydusuna $j$ frekansında yaptığı ölçülerin gözlem denklemleri şöyledir:

```math
\begin{aligned}
P^s_{r,j}&=\rho^s_r+c\,dt_r-c\,dt^s+T^s_r+\mu_jI^s_r+b_{r,j}+b^s_j+\varepsilon,\\
L^s_{r,j}&=\rho^s_r+c\,dt_r-c\,dt^s+T^s_r-\mu_jI^s_r+\lambda_jN^s_{r,j}+\beta_{r,j}+\beta^s_j+\varepsilon .
\end{aligned} \tag{18.1}
```

Rover'ın denklemlerinden base'in denklemlerini çıkarıyor ve "rover eksi base" için $\Delta$ yazıyoruz ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 21. bölüm).
Buna alıcılar arası **tekli fark** (single difference) denir:

```math
\begin{aligned}
\Delta P^s_j&=\Delta\rho^s+c\,\Delta dt+\Delta T^s+\mu_j\Delta I^s+\Delta b_j+\varepsilon,\\
\Delta L^s_j&=\Delta\rho^s+c\,\Delta dt+\Delta T^s-\mu_j\Delta I^s+\lambda_j\Delta N^s_j+\Delta\beta_j+\varepsilon .
\end{aligned} \tag{18.2}
```

Uydunun saati ve bias'ları yok oldu. Aslına bakılırsa iki sinyal uydudan tam aynı anda ayrılmamıştır; aralarında birkaç milisaniyeye varan bir fark
olabilir. Ama bir uydu saatinin hızı yalnızca $10^{-11}$ kadar hatalıdır. Bu, birkaç milisaniyede pikosaniyenin yüzde birkaçı, yani milimetrenin
yaklaşık yüzde biri eder.

Bir koşul var: $b^s_j$ ve $\beta^s_j$ bias'ları belirli bir sinyale aittir. Bunlar yalnızca iki alıcı da *aynı* sinyali izliyorsa birbirini götürür;
örneğin ikisi de `C2W` izlemelidir, biri `C2W`, öteki `C2L` değil ([6. bölüm](06-signals.md)).

Bütün uydularda hâlâ ortak olan kısım, yani alıcı saatlerinin farkı ile alıcı bias'larının farkı, bir referans uyduyu da çıkarırsak yok olur. Buna
**ikili fark** (double difference) denir ve $\nabla\Delta$ ile gösterilir:

```math
\begin{aligned}
\nabla\Delta P_j&=\nabla\Delta\rho+\nabla\Delta T+\mu_j\nabla\Delta I+\varepsilon,\\
\nabla\Delta L_j&=\nabla\Delta\rho+\nabla\Delta T-\mu_j\nabla\Delta I+\lambda_j\nabla\Delta N_j+\varepsilon .
\end{aligned} \tag{18.3}
```

Faz denkleminde yalnızca geometri, atmosferden arta kalan kısım ve **tam sayı kadar dalga boyu** bulunur. Ambiguity'leri kesirli yapan bütün bias'lar
gitmiştir. Tam sayı ambiguity'lerin ilk önce bazlarda kullanılmasının (erken bir örnek: [Counselman ve Gourevitch, 1981][counselman-gourevitch-1981]) ve
bazların bugün de en basit uygulama olmasının nedeni budur.

Gürültü ise birbirini götürmez. Tersine, varyanslar toplanır: İkili fark dört ölçüden oluşur ve standart sapması tek bir ölçününkinin iki katıdır.
Aynısı multipath için de geçerlidir, çünkü iki antendeki yansımaların birbiriyle hiçbir ilgisi yoktur.

| hata | tek ölçüde | ikili farkta |
|---|---|---|
| uydu saati ve bias'ları | metreler | 0 |
| alıcı saati ve bias'ları | 300 km'ye kadar | 0 |
| yayın yörüngesi | yaklaşık 1 ile 2 m arası | bazın her km'si için yaklaşık 0.05 ile 0.1 mm arası |
| iyonosfer | 1 ile 100 m arası | km başına birkaç mm |
| troposfer | 2 ile 25 m arası | milimetreden santimetreye kadar, yükseklik farkı varsa daha fazla |
| fazın multipath'i ve gürültüsü | birkaç mm | bunun iki katı |

(Bunlar büyüklük mertebeleridir; izleyen kısımlarda türetiliyorlar.)

## 18.2 Yörünge hatasından ne kalır

Uydunun hesaplanan konumu $\mathbf e$ kadar hatalı olsun. Bir alıcıya hesaplanan uzaklık, $\mathbf e$ vektörünün bakış doğrultusundaki bileşeni kadar,
yani $\mathbf u_r\cdot\mathbf e$ kadar değişir; $\mathbf u_r$ alıcıdan uyduya giden birim vektördür. Tekli farktaki hata şudur:

```math
\delta(\Delta\rho)=(\mathbf u_2-\mathbf u_1)\cdot\mathbf e . \tag{18.4}
```

Uydu çok uzakta olduğu için iki birim vektör neredeyse aynıdır. Peki aralarındaki fark ne kadardır? Baz vektörü $\mathbf b$, base'in uyduya uzaklığı
$\rho$ olsun. Rover'dan uyduya giden vektör $\rho\mathbf u_1-\mathbf b$ olur. $b\ll\rho$ ise bu vektörün uzunluğu $\rho-\mathbf u_1\cdot\mathbf b$
kadardır ve şunu buluruz:

```math
\mathbf u_2=\frac{\rho\,\mathbf u_1-\mathbf b}{\rho-\mathbf u_1\cdot\mathbf b}\approx\left(\mathbf u_1-\frac{\mathbf b}{\rho}\right)\left(1+\frac{\mathbf u_1\cdot\mathbf b}{\rho}\right)\approx\mathbf u_1-\frac{\mathbf b-(\mathbf u_1\cdot\mathbf b)\,\mathbf u_1}{\rho}. \tag{18.5}
```

Pay, bazın bakış doğrultusuna dik olan kısmıdır. Uzunluğu en çok $b$ olabilir. Öyleyse:

```math
|\delta(\Delta\rho)|\le\frac{b}{\rho}\,\lVert\mathbf e\rVert . \tag{18.6}
```

![Uydu konumundaki hata iki uzaklığı da neredeyse aynı miktarda değiştirir](figures/ch18-orbit-error.svg)

*Uydu konumundaki hata base'in ve rover'ın uzaklıklarına neredeyse eşit girer. Aradaki fark, bazın uydudan görüldüğü açıyla orantılıdır. (Ölçekli
değildir: Gerçekte bu açı 20 km için derecenin yirmide biridir.)*

Akılda tutulacak kural şudur: **Bazın bağıl hatası, uydu uzaklığının bağıl hatasıyla yaklaşık aynı büyüklüktedir**, $\delta b/b\approx\lVert\mathbf e\rVert/\rho$.
Yayın yörüngesi yaklaşık 2 m hatalıdır ([Johnston vd., 2017][johnston-2017]). $\rho=21000$ km ile bu $10^{-7}$ eder: kilometre başına 0.1 mm, 20 km için
2 mm, 100 km için 1 cm. Uyduların hataları birbirinden farklı olduğundan ortalamada bir ölçüde birbirini götürür. Yayın yörüngeleri birkaç on
kilometreye kadar yeterlidir. Daha uzun bazlarda hatası santimetre düzeyinde olan hassas yörüngeler kullanılır; o zaman yörüngeler 1000 km'lik
bir bazda bile sorun olmaz.

Bunu [13. bölümdeki](13-single-point-positioning.md) tek nokta konumuyla karşılaştırın: Orada aynı 2 m sonuca olduğu gibi girer.

## 18.3 Base koordinatlarının etkisi

Base'in koordinatları sabit tutulur. Bu koordinatlar $\mathbf e$ kadar hatalıysa iki şey olur.

**Rover aynı miktarda hatalı olur.** Ölçüler istasyonlar arasındaki vektörü belirler; rover, base artı bu vektördür. Base'deki 1 m hata,
rover'da da 1 m hata demektir. Yazılımın hiçbir kalite göstergesi bunu haber vermez.

**Vektörün kendisi de biraz değişir.** Geometri açısından bütün uyduların mı yoksa base'in mi kaydığı fark etmez. Bu yüzden önceki kısımdaki
akıl yürütme burada da geçerlidir: Bazın hatası, base'in hatasının yaklaşık $b/\rho$ katıdır. $b=20$ km ve 1 m hata için bu, 1 m çarpı
20/21000, yani yaklaşık 1 mm eder. Etkinin bir de yapısı vardır, bu yapı (18.5) eşitliğinden türetilebilir. Bir alıcı $\mathbf d$ kadar kaydırılırsa
uyduya uzaklığı $-\mathbf u\cdot\mathbf d$ kadar değişir. Dolayısıyla yanlış base ile hesaplanan uzaklık farkı (rover eksi base),
olması gerekenden $(\mathbf u_1-\mathbf u_2)\cdot\mathbf e$ kadar büyüktür. En küçük kareler bunu baz vektörünü $\delta\mathbf b$ kadar değiştirerek telafi eder;
bu değişikliğin katkısı $-\mathbf u_1\cdot\delta\mathbf b$ olur. Telafinin eksiksiz olması için her uyduda
$\mathbf u_1\cdot\delta\mathbf b=(\mathbf u_1-\mathbf u_2)\cdot\mathbf e$ sağlanmalıdır.

Base'in *yüksekliği* $h$ kadar hatalı, baz da yatay olsun. Yükseklik açısı $E$ ise $\mathbf u_1\cdot\mathbf e=h\sin E$ ve
$\mathbf b\cdot\mathbf e=0$ olur. Buradan şunu elde ederiz:

```math
\mathbf u_1\cdot\delta\mathbf b=(\mathbf u_1-\mathbf u_2)\cdot\mathbf e=\frac{\mathbf b\cdot\mathbf e-(\mathbf u_1\cdot\mathbf b)(\mathbf u_1\cdot\mathbf e)}{\rho}=-\frac{h\sin E}{\rho}\;\mathbf u_1\cdot\mathbf b . \tag{18.7}
```

Bu eşitliği $\delta\mathbf b=m\mathbf b$ sağlar; ölçek faktörü $m=-h\sin E/\rho$ olur: *Base'in yanlış yüksekliği ölçeği değiştirir*. Yüksekteki
uydularda $m$, yüksekliğin her metresi için yaklaşık $-0.05$ ppm'dir, alçaktaki uydularda sıfıra gider. Tek bir $m$ bütün uydulara birden uymak
zorundadır, bu yüzden sonuç bu değerlerin arasında bir yerde çıkar. Aşağıdaki program etkiyi dairesel yörüngelerde simüle edilmiş uydularla hesaplıyor.

```python
import numpy as np

C, OMEGA = 299792458.0, 7.2921151467e-5


def satellites(t, planes=6, per_plane=5, a=26560e3, inclination=55.0):
    """Earth-fixed positions of a GPS-like constellation in circular orbits [m]."""
    n, i = np.sqrt(3.986004418e14 / a ** 3), np.radians(inclination)
    node = np.repeat(np.arange(planes) * 2 * np.pi / planes, per_plane)
    arg = np.tile(np.arange(per_plane) * 2 * np.pi / per_plane, planes) + 0.7 * node + n * t
    node = node - OMEGA * t
    return a * np.stack([np.cos(node) * np.cos(arg) - np.sin(node) * np.sin(arg) * np.cos(i),
                         np.sin(node) * np.cos(arg) + np.cos(node) * np.sin(arg) * np.cos(i), np.sin(arg) * np.sin(i)], axis=1)


def site(lat, lon, radius=6371e3):
    """Position on a sphere and the unit vectors east, north, up as rows."""
    la, lo = np.radians(lat), np.radians(lon)
    up = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    east = np.array([-np.sin(lo), np.cos(lo), 0.0])
    return radius * up, np.stack([east, np.cross(up, east), up])


def fit(misclosure, base, frame, b, mask=10.0):
    """Change of the baseline (east, north, up) that fits a misclosure of the single differences best."""
    N, g = np.zeros((3, 3)), np.zeros(3)
    for t in range(0, 86164, 600):
        d = satellites(t) - base
        u = d / np.linalg.norm(d, axis=1)[:, None]
        sin_e = u @ frame[2]
        ok = sin_e > np.sin(np.radians(mask))
        G, w = -u[ok] @ frame.T, 1.0 / (1.0 + 1.0 / sin_e[ok] ** 2)
        W = np.diag(w) - np.outer(w, w) / w.sum()                    # clock of the epoch eliminated, chapter 4
        N, g = N + G.T @ W @ G, g + G.T @ W @ misclosure(satellites(t)[ok], base, b, sin_e[ok])
    return np.linalg.solve(N, g)


base, frame = site(47.0, 8.0)
b = 20e3 * frame[0]                                                  # 20 km to the east
distance = lambda s, x: np.linalg.norm(s - x, axis=1)
for name, axis in (("east", 0), ("north", 1), ("up", 2)):
    wrong = frame[axis]                                              # 1 m
    y = lambda s, x, b, sin_e: (distance(s, x + b) - distance(s, x)) - (distance(s, x + wrong + b) - distance(s, x + wrong))
    print(f"base wrong by 1 m {name:5s}: baseline changes by", (1000 * fit(y, base, frame, b)).round(2), "mm (east, north, up)")
```

```text
base wrong by 1 m east : baseline changes by [ 0.   -0.19  0.91] mm (east, north, up)
base wrong by 1 m north: baseline changes by [-0.05 -0.    0.  ] mm (east, north, up)
base wrong by 1 m up   : baseline changes by [-0.54  0.   -0.  ] mm (east, north, up)
```

Yükseklikteki 1 m hata, 20 km'lik bir bazın boyunu 0.5 mm, yani 0.03 ppm uzatır ya da kısaltır. Hata baz doğrultusundaysa baz 0.9 mm eğilir. Demek ki tek
nokta çözümünün yaklaşık konumu *vektör* için yeterince iyidir, ama rover'ın koordinatları için değildir.

## 18.4 Atmosferden ne kalır

**İyonosfer.** Birkaç kilometrelik mesafede iki sinyal neredeyse aynı elektronların içinden geçer. Geriye iki etki kalır. Birincisi düzensizdir:
elektron içeriğindeki dalgalar, bulutlar ve gradyanlar. Sakin zamanlarda km başına 1 ila 2 mm kadardır, hareketli zamanlarda çok daha
fazladır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 26. bölüm; [10. bölüm](10-ionosphere.md)). İkincisi sistematiktir ve iyonosfer
her yerde tamamen aynı olsa bile ortaya çıkar. Rover uyduyu base'den biraz farklı bir zenit açısında görür. Uydunun altındaki noktaya daha
yakınsa sinyali tabakayı daha dik ve daha kısa bir yoldan geçer.

Bu etkinin büyüklüğünü hesaplıyoruz. Düşey doğrultu baz boyunca $b/R$ açısı kadar döner ($R$ Dünya'nın yarıçapıdır). Rover'daki zenit açısı, baz
doğrultusundaki bir uydu için $b/R$ kadar, azimut farkı $A$ olan bir uydu için $b\cos A/R$ kadar daha küçüktür. $z$ zenit açısındaki gecikme $I(z)$
ise:

```math
\Delta I=-\frac{dI}{dz}\,\frac{b\cos A}{R}. \tag{18.8}
```

Bu ihmal edilirse fazda $-\Delta I$ görülür ve en küçük kareler, bunu açıklayacak bir $\delta$ değişikliğini baz uzunluğunda arar. Aynı uydu için geometri
$-\delta\sin z\cos A$ verir. İkisini eşitleyince:

```math
-\delta\,\sin z\cos A=\frac{dI}{dz}\,\frac{b\cos A}{R}\qquad\Rightarrow\qquad\frac{\delta}{b}=-\frac1R\,\frac{1}{\sin z}\,\frac{dI}{dz}. \tag{18.9}
```

Azimut sadeleşir: Hata her yönde bir ölçek değişikliği gibi görünür. Küçük zenit açılarında, yere yakın bir tabaka için
$I(z)\approx I_v(1+\frac12z^2)$ olur ve ölçek hatası $-I_v/R$ çıkar. Düşey elektron içeriği 50 TECU ise L1'de $I_v=8.1$ m ve $I_v/R=1.3$ ppm olur. Alçak
uydularda bunun birkaç katıdır. Eksi işareti şunu söyler: **Tek frekansla ve iyonosfer modeli olmadan işlenen bazlar kısa çıkar.** Bunu 450 km
yükseklikteki ince bir tabakayla sınıyoruz.

```python
def slant(sin_e, vtec=50.0, height=450e3, radius=6371e3):
    """Ionospheric delay on L1 [m] of a thin uniform layer."""
    return 0.162 * vtec / np.sqrt(1.0 - (radius / (radius + height)) ** 2 * (1.0 - sin_e ** 2))


def ionosphere(s, x, b, sin_e):
    """Effect of a uniform ionosphere on the phase difference rover minus base."""
    r = x + b
    d = s - r
    sin_rover = (d @ r) / np.linalg.norm(d, axis=1) / np.linalg.norm(r)
    return -(slant(sin_rover) - slant(sin_e))


for name, axis in (("east", 0), ("north", 1)):
    b = 20e3 * frame[axis]
    change = fit(ionosphere, base, frame, b)
    print(f"20 km to the {name}, 50 TECU: baseline changes by", (1000 * change).round(0), f"mm, scale {change[axis] / 20e3 * 1e6:.1f} ppm")
```

```text
20 km to the east, 50 TECU: baseline changes by [-54.  -0.   0.] mm, scale -2.7 ppm
20 km to the north, 50 TECU: baseline changes by [ -0. -56.  -1.] mm, scale -2.8 ppm
```

Pratik kural: her TECU için 0.05 ile 0.06 ppm arası. Bu, gerçek veride de görülmüştür. pygnsslab ile güneş maksimumuna yakın bir
dönemde ölçülen: İyonosfer ihmal edildiğinde 9.6 km ve 42 km'lik bazlar 19 mm ve 62 mm, yani 2 ve 1.5 ppm kısa çıktı.

**Troposfer.** Gecikme zenitte yaklaşık 2.3 m'dir. Bir model bunun %90'ını ve ortak kısmın neredeyse tamamını giderir. Ama gecikme yüksekliğe
güçlü biçimde bağlıdır: Yükseklikleri 80 m farklı iki istasyonun arasında havanın %1'i bulunur. Bu yüzden model *iki* uçta da, her birinin
kendi yüksekliğiyle hesaplanmalıdır. Geriye su buharının farkı kalır. Bu fark on kilometre kadar bir mesafede, zenitte birkaç milimetre ile bir santimetre
mertebesindedir; iki istasyonun üzerinde farklı hava bulunan dağlık yerlerde daha fazladır. Zenit gecikmesinde kalan hata özellikle yükseklik
için tehlikelidir. Kestirilmezse büyüyerek geçer: 10°'ye kadar inen uydularla, bağıl zenit gecikmesindeki bir milimetrelik hata
yükseklikte yaklaşık üç milimetreye yol açar (alıştırma 18.5).

## 18.5 İkili farklar mı, bilinmeyen olarak saatler mi

(18.2) denklemlerini işlemenin iki yolu vardır. İkili farkları oluşturabiliriz ya da tekli farklarla kalıp her epok için bir saat farkı
kestirebiliriz. *İkili farkların korelasyonu hesaba katılırsa* ikisinin aynı sonucu verdiği [4. bölümde](04-least-squares.md), 4.11 kısmında
kanıtlanmıştı. Bütün ikili farklar referans uyduyu içerir. Tekli farkların varyansı $\sigma^2$ ise ikili farkların kovaryans matrisi
$\sigma^2(\mathbf I+\mathbf 1\mathbf 1^\top)$ olur: köşegende ikiler, geri kalan her yerde birler. Bu matrisi köşegen sayan daha kötü bir konum
ve yanlış standart sapmalar elde eder; tam sayı aramasındaki uzaklıklar da yanlış olur.

**Hangi uydunun referans olduğu fark etmez.** $\mathbf D$ farkları uydu 1'e göre, $\mathbf D'$ ise uydu 5'e göre oluştursun. Uydu 5'e göre alınan
her fark, uydu 1'e göre alınan iki farkın farkıdır: $(x_i-x_5)=(x_i-x_1)-(x_5-x_1)$. Öyleyse $\mathbf D'=\mathbf M\mathbf D$ yazılabilir; $\mathbf M$ sıfır, bir
ve eksi birlerden oluşan bir kare matristir. Aynı düşünce ters yönde de geçerli olduğundan $\mathbf M$ matrisinin tersi vardır ve bu tersin elemanları da tam
sayıdır. Bunun iki sonucu var:

* *Gerçel değerli bilinmeyenler:*
  $\mathbf D'^\top(\mathbf D'\mathbf R\mathbf D'^\top)^{-1}\mathbf D'=\mathbf D^\top\mathbf M^\top(\mathbf M\mathbf D\mathbf R\mathbf D^\top\mathbf M^\top)^{-1}\mathbf M\mathbf D=\mathbf D^\top(\mathbf D\mathbf R\mathbf D^\top)^{-1}\mathbf D$.
  Normal denklemler birebir aynıdır.
* *Tam sayılar:* $\mathbf M$ unimodülerdir, yani [17.6 kısmındaki](17-integer-ambiguities.md) anlamda izin verilen bir dönüşümdür. Tam sayılı en
  küçük kareler aynı tam sayıları başka bir düzende, aynı konumu ve aynı ratio değerini verir.

Basit yuvarlama ise referans uyduya bağlı olurdu; bu da yuvarlamayı kullanmamak için bir neden daha. Referans seçilen uydu batarsa başka birine geçilir ve o ana kadar
bilinen tam sayılar dönüştürülebilir: $N_{i5}=N_{i1}-N_{51}$.

**Bilinmeyen olarak tekli farklar.** Çok sayıda epoku işleyen bir filtrede referans değiştirmek zahmetlidir. Uydu başına metre biriminde tek bir
$A^s_j=\lambda_j\Delta N^s_j+\Delta\beta_j$ ambiguity'sini saatlerle birlikte taşımak daha basittir. RTKLIB de ambiguity'leri aynı nedenle bu biçimde
tutar ([Takasu ve Yasuda, 2009][takasu-yasuda-2009]). Bu tekli fark ambiguity'lerinin iki özelliği vardır.

1. *Tam sayı değildirler*, çünkü alıcıların $\Delta\beta_j$ faz bias'larını içerirler.
2. *Saatten ayrılamazlar.* Saate 1 m ekleyip bütün ambiguity'lerden 1 m çıkarırsak faz denklemleri değişmez. Düzeyi yalnızca kod belirler, o da
   birkaç desimetreye kadar. Bu, faz kısmındaki bir rank eksikliğidir ([4. bölüm](04-least-squares.md)); onu kod ve zayıf bir ön bilgi (a priori) giderir.

İki uydunun farkında ikisi de ortadan kalkar: $A^s_j-A^p_j=\lambda_j(\Delta N^s_j-\Delta N^p_j)$. Yani filtre elverişli bilinmeyenlerle çalışır, sıra tam
sayılara gelince şunları oluştururuz:

```math
a_{sp}=\frac{A^s_j-A^p_j}{\lambda_j},\qquad \mathbf Q_{\hat a}=\mathbf C\,\mathbf Q_{\hat x}\,\mathbf C^\top, \tag{18.10}
```

Burada $\mathbf C$ matrisinin satırlarında $1/\lambda_j$ ve $-1/\lambda_j$ bulunur. Bulunan tam sayılar (17.11) koşullandırmasıyla filtrenin durumuna geri
aktarılır.

Farklar yalnızca alıcı bias'ları aynı olan bir uydu *grubu* içinde alınabilir: aynı uydu sistemi, aynı frekans ve iki alıcıda aynı sinyal çifti.
Bazı uydular iki uçta da `L2W` ile, ötekiler rover'da `L2X`, base'de `L2W` ile izleniyorsa bunlar iki ayrı gruptur ve her birinin kendi referansı olur. Tek
uydulu bir grup hiç tam sayı vermez. (Her uydusunun dalga boyu farklı olan GLONASS, [20. bölümde](20-glonass.md) anlatılan ek özeni ister.)

## 18.6 Bir epok yeter: simülasyon

Şimdi hepsini bir araya getiriyoruz. Aralarında 280 m bulunan iki alıcı, sekiz uyduyu iki frekansta, tek bir epok boyunca gözlüyor. Saatler, alıcı
bias'ları ve ambiguity'ler rastgele çekiliyor; kod ve faza her zamanki gürültüleri ekleniyor. Önce ikili farklarla ve iki ayrı referans uyduyla
çözüyoruz.

```python
from pygnsslab.positioning.lambda_ar import bootstrap_success_rate, lambda_search

lam = C / np.array([1575.42e6, 1227.60e6])
az = np.radians([20, 75, 130, 185, 230, 290, 330, 60])
el = np.radians([35, 62, 25, 48, 15, 70, 30, 12])
u = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)
baseline = np.array([120.0, -250.0, 30.0])                            # rover minus base: east, north, up [m]
s_code, s_phase = 0.3, 0.003                                          # one observation at the zenith [m]
var = 2.0 * (1.0 + 1.0 / u[:, 2] ** 2)                                # single difference: this times sigma squared

rng = np.random.default_rng(12)
n_sd = rng.integers(-10 ** 6, 10 ** 6, size=(8, 2))                   # single-difference ambiguities, true values
common = -u @ baseline + C * 2.7e-4                                   # geometry and difference of the receiver clocks
noise = rng.normal(size=(8, 4)) * np.sqrt(var)[:, None]
code = common[:, None] + [3.1, -1.7] + s_code * noise[:, :2]          # with receiver code biases
phase = common[:, None] + [0.071, 0.038] + lam * n_sd + s_phase * noise[:, 2:]      # and phase biases


def fix(x, Q, C_, position=slice(0, 3)):
    """Fixed position from the float solution; the rows of C_ form the integer combinations."""
    a, Qa = C_ @ x, C_ @ Q @ C_.T
    z, dist = lambda_search(a, Qa)
    return x[position] - Q[position] @ C_.T @ np.linalg.solve(Qa, a - z[0]), z[0], dist[1] / dist[0]


def double_differences(ref):
    D = np.delete(np.eye(8), ref, axis=0)
    D[:, ref] = -1.0
    y = np.vstack([D @ code, D @ phase]).T.reshape(2, 2, 7).transpose(1, 0, 2).ravel()   # P1, P2, L1, L2
    A = np.hstack([np.vstack([-D @ u] * 4), np.vstack([np.zeros((14, 14)), np.kron(np.diag(lam), np.eye(7))])])
    W = np.kron(np.diag([s_code ** -2] * 2 + [s_phase ** -2] * 2), np.linalg.inv(D @ np.diag(var) @ D.T))
    Q = np.linalg.inv(A.T @ W @ A)
    x = Q @ A.T @ W @ y
    return x, fix(x, Q, np.hstack([np.zeros((14, 3)), np.eye(14)])), (D @ n_sd).T.ravel()


for ref in (0, 7):
    x, (fixed, z, ratio), truth = double_differences(ref)
    print(f"reference satellite {ref + 1}: float error {(x[:3] - baseline).round(2)} m,"
          f" fixed error {(1000 * (fixed - baseline)).round(1)} mm, ratio {ratio:.1f}, integers right: {np.array_equal(z, truth)}")
print("float minus true L1 ambiguities, reference 8:", (x[3:10] - truth[:7]).round(1))
```

```text
reference satellite 1: float error [-0.53  0.33  0.46] m, fixed error [-6.7 -2.5 -1.1] mm, ratio 4.9, integers right: True
reference satellite 8: float error [-0.53  0.33  0.46] m, fixed error [-6.7 -2.5 -1.1] mm, ratio 4.9, integers right: True
float minus true L1 ambiguities, reference 8: [ 2.9  2.  -0.9  1.7  2.5  4.4  4.7]
```

Float ambiguity'ler beş çevrime varan hatalar taşıyor, yine de tam sayı en küçük kareler 14 tanesinin hepsini buluyor. Konum hatası 0.8 m'den 7 mm'ye
düşüyor. Öngörüldüğü gibi referans uydunun seçimi hiçbir şeyi değiştirmiyor. Şimdi aynı veriyi tekli farklar, saatler ve zayıf bir ön bilgiyle, yani
bir filtrenin yaptığı gibi işliyoruz.

```python
y = np.concatenate([code.T.ravel(), phase.T.ravel()])
clock_columns = np.vstack([np.kron(np.eye(2), np.ones((8, 1)))] * 2)            # one clock per frequency
A = np.hstack([np.vstack([-u] * 4), clock_columns, np.vstack([np.zeros((16, 16)), np.eye(16)])])
W = np.diag(1.0 / np.concatenate([np.tile(var, 2) * s_code ** 2, np.tile(var, 2) * s_phase ** 2]))
level = np.median(code, axis=0)                                                  # clocks and ambiguities from the code
x0 = np.concatenate([np.zeros(3), level, (phase - level).T.ravel()])
prior = np.diag(1.0 / np.array([1000.0] * 5 + [300.0] * 16) ** 2)
Q = np.linalg.inv(A.T @ W @ A + prior)
x = x0 + Q @ A.T @ W @ (y - A @ x0)

pairs = np.kron(np.diag(1.0 / lam), np.hstack([-np.ones((7, 1)), np.eye(7)]))    # equation (18.10)
fixed, z, ratio = fix(x, Q, np.hstack([np.zeros((14, 5)), pairs]))
print(f"float error {(x[:3] - baseline).round(2)} m, fixed error {(1000 * (fixed - baseline)).round(1)} mm, ratio {ratio:.1f}")
levels = fix(x, Q, np.hstack([np.zeros((14, 5)), pairs]), slice(5, 13))[0]                   # fixed L1 ambiguities [m]
print("fixed single-difference ambiguities on L1, fractional part:", ((levels / lam[0]) % 1).round(2))
print("the same integers as before:", np.array_equal(z, double_differences(0)[2]))
```

```text
float error [-0.53  0.34  0.46] m, fixed error [-6.7 -2.5 -1.1] mm, ratio 4.9
fixed single-difference ambiguities on L1, fractional part: [0.55 0.55 0.55 0.55 0.55 0.55 0.55 0.55]
the same integers as before: True
```

Aynı konum, aynı ratio, aynı tam sayılar. Göstermek istediğimiz buydu: Fark alıp almamak bir kolaylık sorunudur, doğruluk sorunu değil. Kesirli kısımların
yazıldığı satır, sözünü ettiğimiz iki özelliği gösteriyor. Tam sayılar kullanıldıktan sonra da sekiz tekli fark ambiguity'si tam sayı değildir, ama hepsinin
kesirli kısmı *aynıdır*. Bu kısım alıcı bias'ını ve saatin hatasını içerir.

Tek bir epok ne kadar güçlüdür? [17. bölümdeki](17-integer-ambiguities.md) başarı oranı bunu veri olmadan yanıtlar: Varsaydığımız gürültüyle, sekiz uydu ve
iki frekansta %99, tek frekansta ise yalnızca %10. İkinci frekans bu kadar değerlidir, çünkü aynı uzaklık için ikinci ve bağımsız bir tam sayı
getirir: Yanlış bir konumun hem 19.0 cm'lik *hem de* 24.4 cm'lik dalgaların tam katlarına aynı anda uyması gerekirdi. Tek frekansta daha çok uydu, daha iyi
bir kod ya da birkaç dakika gerekir.

## 18.7 Aynısı gerçek veriyle

Depoda (repository) İsviçre'de, Zimmerwald'daki iki sabit istasyonun üç saatlik ölçüleri var: ZIMM (base) ve ZIM2 (rover). Aralarında 18.8 m
bulunuyor ve yalnızca GPS kullanılıyor. İkisinin de koordinatları analiz merkezi CODE'un günlük çözümünden biliniyor. **Her epoku kendi başına**, yayın
yörüngeleriyle, atmosfer ve anten düzeltmesi olmadan işliyoruz.

Simülasyona göre bir yeni adım var: Uzaklıklar, uyduların *gönderilme* anındaki konumlarından hesaplanmalıdır. Gönderilme anı, alım anı eksi yolculuk süresidir;
pseudorange, alıcı saatinin hatası dahil, ikisini de içerir ([13. bölüm](13-single-point-positioning.md)). Bu hesap iki alıcı için ayrı ayrı yapılır.
Bunun neden önemli olduğunu 18.10 kısmı açıklıyor.

```python
from pygnsslab import io
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.observables import select_signals

rover_obs = io.read_rinex_obs("tests/data/ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz")
base_obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
ephemeris = BroadcastEphemeris(io.read_rinex_nav("tests/data/brdc1000.24n.gz"))
x_base = np.array([4331296.7974, 567556.2244, 4633134.1571])                     # known coordinates [m]
x_known = np.array([4331299.6073, 567537.6690, 4633133.9367])                    # of the rover, for comparison only
rov, bas = (select_signals(o, "G", ("1", "2"), require_phase=True) for o in (rover_obs, base_obs))
both = [s for s in rov.sats if s in bas.sats]
ir, ib = ([list(o.sats).index(s) for s in both] for o in (rov, bas))


def calculated(x, sats, t, code):
    """Distance minus satellite clock [m], and unit vectors, for one receiver."""
    _, clock = ephemeris.state(sats, t, -code / C)
    s, clock = ephemeris.state(sats, t, -code / C - clock)                       # time of emission
    turn = OMEGA * np.linalg.norm(s - x, axis=1) / C                             # rotation of the Earth meanwhile
    s = np.stack([s[:, 0] * np.cos(turn) + s[:, 1] * np.sin(turn),
                  s[:, 1] * np.cos(turn) - s[:, 0] * np.sin(turn), s[:, 2]], axis=1)
    rho = np.linalg.norm(s - x, axis=1)
    return rho - C * clock, (s - x) / rho[:, None]


def one_epoch(k):
    """Float position, fixed position and ratio of one epoch."""
    t = rover_obs.epochs[k]
    single = np.hstack([rov.code[k, ir] - bas.code[k, ib], rov.phase[k, ir] - bas.phase[k, ib]])      # P1 P2 L1 L2
    good = np.isfinite(single).all(axis=1)
    single, sats = single[good], np.array(both)[good]
    at_base, u = calculated(x_base, sats, t, bas.code[k, ib][good, 0])
    sin_e = u @ x_base / np.linalg.norm(x_base)
    keep = sin_e > np.sin(np.radians(10.0))
    n, ref = keep.sum(), np.argmax(sin_e[keep])                                  # reference: the highest satellite
    D = np.delete(np.eye(n), ref, axis=0)
    D[:, ref] = -1.0
    V = np.linalg.inv(D @ np.diag(2.0 * (1.0 + 1.0 / sin_e[keep] ** 2)) @ D.T)
    W = np.kron(np.diag([s_code ** -2] * 2 + [s_phase ** -2] * 2), V)
    Aa = np.vstack([np.zeros((2 * n - 2, 2 * n - 2)), np.kron(np.diag(lam), np.eye(n - 1))])
    x = x_base.copy()                                                            # start at the base
    for _ in range(3):
        at_rover, u = calculated(x, sats, t, rov.code[k, ir][good, 0])
        y = (D @ (single - (at_rover - at_base)[:, None])[keep]).T.ravel()       # observed minus calculated
        A = np.hstack([np.vstack([-D @ u[keep]] * 4), Aa])
        Q = np.linalg.inv(A.T @ W @ A)
        est = Q @ A.T @ W @ y
        x = x + est[:3]
    correction, _, ratio = fix(np.concatenate([np.zeros(3), est[3:]]), Q, np.hstack([np.zeros((2 * n - 2, 3)), np.eye(2 * n - 2)]))
    return x, x + correction, ratio


results = [one_epoch(k) for k in range(rover_obs.n_epochs)]
lat, lon, _ = (float(v) for v in ecef_to_geodetic(x_known))
error = lambda i: 1000 * ecef_to_enu(np.array([r[i] for r in results]) - x_known, lat, lon)
ratios = np.array([r[2] for r in results])
print(f"{len(results)} epochs, ratio: smallest {ratios.min():.1f}, median {np.median(ratios):.0f}")
print("float, RMS east, north, up     [mm]:", np.sqrt((error(0) ** 2).mean(axis=0)).round(0))
print("fixed, RMS east, north, up     [mm]:", np.sqrt((error(1) ** 2).mean(axis=0)).round(1))
print("fixed, mean of all epochs      [mm]:", error(1).mean(axis=0).round(1))
print("fixed, largest single error    [mm]:", np.abs(error(1)).max(axis=0).round(1))
```

```text
360 epochs, ratio: smallest 13.5, median 44
float, RMS east, north, up     [mm]: [137. 196. 376.]
fixed, RMS east, north, up     [mm]: [1.5 1.8 4.2]
fixed, mean of all epochs      [mm]: [0.2 0.5 0.1]
fixed, largest single error    [mm]: [ 5.2  5.4 12.3]
```

360 epokun hepsi fixed. Her biri yalnızca kendi ölçüleriyle, 8 ile 10 arası uyduyla çözüldü ve hiçbirinde yanlış tam sayı yok. Float konumlar desimetreler
düzeyinde, fixed konumlar 1.5 mm, 1.8 mm ve 4 mm saçılıyor. [17. bölümdeki](17-integer-ambiguities.md) 100 katlık kazanç yalnızca kuramda kalmıyor. Hatta saçılma,
simülasyonun formal değerlerinden iki üç kat daha küçüktür: Bunlar açık bir yerde duran iyi antenlerdir, bizim 0.3 m ve 3 mm değerlerimiz ise temkinliydi.
İki antenin tipi farklıdır. Bunu ihmal etmek burada bir milimetreden az hataya yol açar, ama buna güvenilmez (18.12 kısmı).

![Gerçek bir bazın 360 tek epokunun float ve fixed konumları](figures/ch18-real-rtk.svg)

*Ölçüm: ZIMM - ZIM2 bazının birbirinden bağımsız 360 tek epok çözümü, bilinen konumdan farkları. Solda float, sağda fixed çözümler. Sağdaki
resmin ölçeği yüz kat büyüktür.*

pygnsslab'ın tam hesap motoru bu dosya için pratikte aynı sayıları veriyor:

```python
from pygnsslab.positioning.relative import RelativeConfig, relative

solution = relative(rover_obs, base_obs, ephemeris, x_base, None, RelativeConfig(mode="kinematic", code_sigma=0.3))
difference = ecef_to_enu(solution.xyz - x_known, lat, lon) * 1000
print("pygnsslab, RMS east, north, up [mm]:", np.sqrt((difference ** 2).mean(axis=0)).round(1),
      " fixed:", f"{solution.extra['fixed'].mean():.0%}")
```

```text
pygnsslab, RMS east, north, up [mm]: [1.5 1.8 4.2]  fixed: 100%
```

## 18.8 Filtre, statik ve kinematik

Daha uzun oturumlarda ve daha uzun bazlarda epoklar bir filtreyle birbirine bağlanır. Durum şunları içerir:

| durum | nasıl değişir | neden |
|---|---|---|
| rover'ın konumu | statik: sabit. Kinematik: her epokta yeni ya da random walk | hareketli anten herhangi bir yerde olabilir |
| saat farkı, uydu sistemi ve frekans başına | her epokta yeni | kuvars saatler sıçrar; alıcıların kod bias'larını içerir |
| bağıl zenit ıslak gecikmesi | random walk, $\sqrt{\text{s}}$ başına 0.1 mm | yavaş değişir |
| uydu başına iyonosfer gecikmesi, rover eksi base | Gauss-Markov süreci | bir sonraki kısım |
| uydu ve frekans başına ambiguity | sabit, cycle slip'ten sonra yeni | alıcıların faz bias'larını içerir |

Konum her seferinde yeni olsa bile son üç satırdaki bilinmeyenler epokları birbirine bağlar. Bu yüzden hareketli bir alıcı da uzun gözlemden yarar
görür: Ambiguity'leri giderek daha iyi bilinir, onlarla birlikte her tek konum da iyileşir.

Her epokta float durum (18.10) ve (17.11) ile fixed duruma çevrilir. Filtrenin kendisi float durumla devam eder. Bir epokta tam sayılar yanlışsa sonraki
epoklar bundan etkilenmez. Bunun bedeli, bulunan bir tam sayının sonradan kesin bilgi olarak kullanılmamasıdır; her epokta yeniden doğrulanması gerekir, bu
da hızlıdır.

**Statik oturumlar.** Duran bir alıcıda, artık batmış uyduların ambiguity'leri de konum hakkında bilgi taşır. Bunlar filtrede sabit olarak tutulursa
oturumun *bütün* ambiguity'leri en sonda birlikte çözülebilir. En iyi son konum böyle elde edilir.

## 18.9 Daha uzun bazlar: ağırlıklı iyonosfer

100 m'de iyonosferi unutabiliriz. 500 km'de onu elimine etmek zorundayız. Peki 10 km'de ne yapacağız? İki uç da iyi değildir. İyonosferi ihmal edersek
birkaç santimetrelik hatalar tam sayıları bozar. Ionosphere-free kombinasyonla elimine edersek iki istasyon arasındaki farkın *küçük* olduğu bilgisini
çöpe atarız; bedeli de üç kat gürültü ve tam sayıların çabuk bulunamamasıdır.

Çıkış yolu, tam olarak bildiğimiz kadarını kullanmaktır. $\Delta I$ farkı bir bilinmeyendir ve biz ona bir ölçü ekleriz
([Schaffrin ve Bock, 1988][schaffrin-bock-1988]):

```math
0=\Delta I^s+\varepsilon_I,\qquad \sigma_I=k\,b, \tag{18.11}
```

Burada $b$ bazın uzunluğu, $k$ ise kilometre başına birkaç milimetrelik bir sabittir. Sıfır değeri en iyi tahminimizdir; standart sapma bu tahminin ne kadar
iyi olduğunu söyler.

**Bunun fazlara etkisi.** Tam sayıları bilinen bir uydu alalım. İki faz $L_1=g-I$ ve $L_2=g-\mu I$ verir. Burada $g$ aradığımız geometrik kısımdır, GPS için
$\mu=\mu_2=1.647$ olur. $I$, standart sapması $\sigma_I$ olan ek bir hata gibi ele alınırsa iki fazın kovaryans matrisi şöyledir:

```math
\mathbf R=\sigma_L^2\,\mathbf I+\sigma_I^2\,\mathbf m\mathbf m^\top,\qquad \mathbf m=\begin{pmatrix}1\\\mu\end{pmatrix}. \tag{18.12}
```

Bunun tersi, 4. bölümdeki matris tersi lemmasından (matrix inversion lemma) çıkar. $g$ hakkındaki bilgi $\mathbf 1^\top\mathbf R^{-1}\mathbf 1$ kadardır ve
şunu elde ederiz:

```math
\frac{1}{\sigma_g^2}=\frac{1}{\sigma_L^2}\left[2-\frac{\sigma_I^2(1+\mu)^2}{\sigma_L^2+\sigma_I^2(1+\mu^2)}\right]. \tag{18.13}
```

İki sınır durum tanıdıktır. $\sigma_I\to0$ için $\sigma_g=\sigma_L/\sqrt2$ olur: iki fazın ortalaması. $\sigma_I\to\infty$ için ise:

```math
\sigma_g=\sigma_L\,\frac{\sqrt{1+\mu^2}}{\mu-1}=2.98\,\sigma_L , \tag{18.14}
```

Bu, ionosphere-free kombinasyonun gürültüsüdür. Yani tek bir model iki durumu da, aralarındaki her şeyi de kapsar; bazın uzunluğu modeli bir uçtan ötekine
götürür. *Konum* açısından geçiş, $\sigma_I$ faz gürültüsü kadar, yani birkaç milimetre olduğunda gerçekleşir; bu da ilk kilometrelerin içindedir.

**Bunun tam sayılara etkisi.** Tam sayılar için bu koşul çok daha uzun süre işe yarar: $\sigma_I$ dalga boyunun küçük bir parçası olduğu sürece. 18.6
kısmındaki geometriyle, tek epokun başarı oranını ve fixed konumun hassasiyetini hesaplıyoruz. Bilinmeyen gecikmeleri, (18.12)'deki gibi varyanslarını
kovaryans matrisine ekleyerek elimine ediyoruz.

```python
D = np.hstack([-np.ones((7, 1)), np.eye(7)])
A = np.hstack([np.vstack([-D @ u] * 4), np.vstack([np.zeros((14, 14)), np.kron(np.diag(lam), np.eye(7))])])
white = np.kron(np.diag([s_code ** 2] * 2 + [s_phase ** 2] * 2), D @ np.diag(var) @ D.T)
mu = (lam / lam[0]) ** 2
m = np.concatenate([mu, -mu])                                           # code +, phase -
print("sigma_I [mm]  success rate  fixed position, sigma E N U [mm]")
for sigma_i in (0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 100.0):
    R = white + sigma_i ** 2 * np.kron(np.outer(m, m), D @ D.T)
    Q = np.linalg.inv(A.T @ np.linalg.inv(R) @ A)
    Q_fixed = Q[:3, :3] - Q[:3, 3:] @ np.linalg.solve(Q[3:, 3:], Q[3:, :3])
    print(f"{1000 * sigma_i:9.0f} {bootstrap_success_rate(Q[3:, 3:]):13.4f}     ", (1000 * np.sqrt(np.diag(Q_fixed))).round(1))
```

```text
sigma_I [mm]  success rate  fixed position, sigma E N U [mm]
        0        0.9907      [ 5.3  4.2 10.3]
        1        0.9907      [ 5.4  4.3 10.5]
        3        0.9846      [ 6.2  5.  12.1]
       10        0.9017      [10.3  8.8 20.6]
       30        0.3715      [17.6 14.7 35. ]
      100        0.0078      [21.6 17.3 42.1]
   100000        0.0000      [22.2 17.7 43.1]
```

Kilometre başına 3 mm ile üçüncü satır 1 km'lik, dördüncü satır 3 km'lik, beşinci satır 10 km'lik baza karşılık gelir. İlk kilometrelerde tek epok yeter. 10
km'de tam sayıları üç denemeden birinde çözer, 30 km'de pratikte hiç çözemez. Orada geometrideki değişim ambiguity'leri gecikmelerden ayırana kadar
filtrenin veri toplaması gerekir.

**Gecikmenin zaman içindeki davranışı.** Gecikme epoktan epoka yavaş değişir. Filtrede bu, korelasyon süresi $\tau$ olan bir Gauss-Markov sürecidir
([5. bölüm](05-kalman-filter.md)):

```math
\Delta I_k=\varphi\,\Delta I_{k-1}+w,\qquad \varphi=e^{-\Delta t/\tau},\qquad \mathrm{Var}(w)=(1-\varphi^2)\,(k\,b)^2 . \tag{18.15}
```

Değer gezinir, ama hep sıfıra doğru geri çekilir ve varyansı $(kb)^2$ olarak kalır. Random walk olsaydı bu koşul birkaç dakika sonra unutulurdu. Rover base'e
yaklaştıkça $b$ küçülür, varyans daralır ve tam sayıları bulmak kolaylaşır. Kullanılacak uzunluk o andaki uzunluktur, oturumun ortalaması değil.

Şekil bunun ne kadar sürdüğünü gösteriyor. Bu bölümün gürültü değerleriyle, yalnızca kovaryanslardan hesaplandı.

![Baz uzunluğuna göre ambiguity'lerin çözülebilmesi için geçen süre](figures/ch18-time-to-fix.svg)

*Simülasyon: hareketli bir rover için bütün ambiguity'lerin bootstrapping başarı oranı %99.9'a ulaşana kadar geçen süre (30 s aralık, iyonosferin
korelasyon süresi 300 s, bağıl zenit gecikmesi kestiriliyor, yedi başlangıç anının medyanı). Düz çizgiler: $k$ = 3 mm/km, kesikli çizgiler: 1 mm/km.*

Birkaç kilometreye kadar tam sayılar iki uydu sistemiyle bir dakika içinde, yalnız GPS ile birkaç dakika içinde bulunur. (Daha gevşek olan %99 koşulu için,
tablonun gösterdiği gibi, çoğu zaman tek epok yeter.) Sonra süre hızla artar ve uzun bazlarda, iyonosfer hakkında hiçbir şey bilmeyen bir modelin değerine
yaklaşır. Bu noktadan sonra uzunluğun önemi kalmaz ve baz, PPP gibi davranır. Süreyi en çok kısaltan şey daha fazla uydudur. $k$ sabiti üzerinde de
düşünmeye değer: $k=1$ mm/km ile fixed çözüm çok daha erken gelir, ama iyonosfer hareketliyse model tutamayacağı bir söz verir ve sonuç yanlış tam sayılar olur.

**Bugün $k$ ne kadar?** Base istasyonu bunu, daha hiçbir tam sayı bilinmeden ölçebilir. İyonosferi 450 km yükseklikte ince bir tabaka gibi düşünelim. Uyduya giden doğrultunun bu tabakayı deldiği nokta uyduyla
birlikte, genellikle 50 ila 200 m/s hızla ilerler. Birkaç dakika sonra 20 km ötededir. Gecikmenin bu yolda ne kadar değiştiği iki frekansın fazlarından birkaç milimetre doğrulukla bulunur.
Bilinmeyen ambiguity'ler iki epokta da aynı olduğu için birbirini götürür:

```math
\Delta I=\frac{\Delta(L_1-L_2)}{f_1^2/f_2^2-1},\qquad k\approx\mathrm{RMS}\left(\frac{\Delta I'}{s}\right),
```

Burada $s$, noktanın aldığı yoldur. Üs işareti, önceden üç şeyin çıkarıldığını gösterir: yükseklik açısıyla gelen değişim, bir düzlem ve bütün tabakanın zamanla değişimi. Bunlar düzgün bir iyonosferden gelir ve
kısa bir bazı pek bozmaz. Geriye kalan, uydudan uyduya değişir.

Bu bir tahmindir, bazın kendisinin ölçülmesi değildir. Nokta ilerlerken gecikme zamanla da değişir. Birkaç milimetrelik faz gürültüsü de 20 km üzerinde mm/km'nin onda birkaçı gibi görünür. Tahminin ne kadar iyi olduğunu
üç günde 5 ila 25 km'lik altı baz gösteriyor. Sonradan, çözülmüş tam sayılarla bulunan büyüklük, ortanca değerle tahminin 1.3 katıydı; saatlerin %80'inde 0.4 ile 2.4 katı arasında kaldı. Bu kesin bir değer değildir, ama sakin yeri
tehlikeli yerden ayırır: Almanya ve İtalya'da tahmin sakin günlerde çoğunlukla 1 mm/km'nin altında, 11 Mayıs 2024'teki jeomanyetik fırtınada 1 ila 3 mm/km idi. İsveç'in kuzeyinde, kutup ışıklarının altındaki Kiruna'da ise fırtınada 5 ila
20 mm/km çıktı. Sabit bir $k=3$ mm/km birinci durum için fazla büyük, sonuncusu için fazla küçüktür.

Tam sayılar bir kez çözülünce uyduların gecikmeleri milimetre düzeyinde bilinir. O zaman büyüklükleri doğrudan onlardan öğrenilebilir ve $k$ daha da küçültülebilir.

**Troposfer.** Birkaç kilometreden sonra ya da birkaç yüz metrelik yükseklik farkında, bütün baz için bir bağıl zenit ıslak gecikmesi kestirilir. İki
istasyon uyduları neredeyse aynı yükseklik açılarında gördüğünden, zenit gecikmelerinin yalnızca *farkı* belirlenebilir. Yüzlerce kilometrede yükseklik açıları
birbirinden ayrılmaya başlar ve iki gecikme ayrı ayrı bulunabilir.

Kestirilen bir bilinmeyenin, "bilinmiyor" sözünün karşılığı olan bir sayıya ihtiyacı vardır. İkisinden de bir model çıkarıldıktan sonra, komşu istasyonların zenit gecikmeleri ne kadar farklıdır? Bunun cevabını IGS analiz
merkezlerinin ağ çözümleri verir. CODE'un troposferinde, 2024 ve 2025'in sekiz gününde bu fark 1 km'nin altında 3 mm (RMS), 1 ila 5 km'de 5 mm, 5 ila 15 km'de 5 ila 8 mm ve 15 ila 30 km'de 10 ila 21 mm idi.

Sağlamcı davranıp 10 cm ile başlamak akla yakın gelir. Ama fazla serbest bırakılan bir bilinmeyen güvenli değil, zararlıdır. Uydular açısından zenit gecikmesindeki hata ile yükseklik neredeyse aynı görünür (18.4 kısmı) ve float
ambiguity'ler ikisinin de peşinden gider. Varşova'da, base istasyonundan en çok 14 km uzaklaşan bir sürüşte, başlangıç değeri 10 cm iken epokların %37'si, bu uzaklığın değeri olan 13 mm iken %66'sı fixed oldu. Başka hiçbir şey
değiştirilmedi.

**Sınır nerede.** Birkaç on kilometreden sonra tek baz hız üstünlüğünü yitirir. Seçenekler, bir referans istasyonu ağı ([21. bölüm](21-network-rtk.md)) ya da
PPP'dir.

## 18.10 İki alıcı aynı anda ölçmez

İki ölçünün farkı ancak ikisi de aynı ana aitse anlamlıdır. Peki "aynı" ne kadar kesin olmalı? Cevap için tek bir sayı gerekir: bir uyduya olan uzaklığın
değişme hızı.

**Uzaklığın değişme hızı (range rate).** Uydu, yarıçapı $a$ olan bir çember üzerinde $v$ hızıyla hareket etsin. Uzaklık, hızın bakış doğrultusundaki bileşeni
kadar değişir. Hız yarıçapa diktir; bu yüzden bu bileşen en çok $v\sin\eta$ olabilir. Burada $\eta$, uydudan bakıldığında alıcı ile Dünya'nın merkezi arasındaki
açıdır. Dünya üzerindeki bir alıcı için $\sin\eta\le R/a$ geçerlidir ve bu sınıra ufukta ulaşılır:

```math
|\dot\rho|\le v\,\frac{R}{a}=3874\,\frac{6371}{26\,560}=929\ \text{m/s}. \tag{18.16}
```

Dünya'nın dönmesi alıcıyı uyduyla birlikte taşır ve bu hızın bir kısmını götürür. Pratikte, doğan ya da batan GPS uyduları için 750 ila 800 m/s'ye kadar değerler,
arkın en yüksek noktasında ise sıfır bulunur.

**Zamanlar 4 ms farklıysa ne olur?** Birçok basit alıcı saatini ayarlamaz. Dosyalarında 10:00:00.996 gibi zamanlar bulunur, base istasyonu ise 10:00:01.000
verir. 4 ms içinde bir uyduya olan uzaklık en çok şu kadar değişir:

```math
800\ \text{m/s}\times0.004\ \text{s}=3.2\ \text{m}, \tag{18.17}
```

Bu miktar her uydu için farklıdır; batan uydularda pozitif, doğanlarda negatiftir. Hiçbir farkta yok olmaz. İki ölçüyü doğrudan birbirinden çıkarıp ikisi için de aynı
uydu konumunu kullanan, metrelerce hata yapar; bu on altı dalga boyu demektir. Hatanın 1 mm'nin altında kalması için zamanların yaklaşık bir mikrosaniyeye kadar bilinmesi
gerekir.

Neyse ki bu kolaydır, çünkü zamanı kod söyler. Her alıcıya olan uzaklık, uydunun *o alıcıya ait* gönderilme anındaki konumuyla hesaplanır:

```math
t^s=t_{\mathrm{tag}}-\frac{P}{c}-dt^s, \tag{18.18}
```

Burada $t_{\mathrm{tag}}$ dosyada yazan zamandır. Alıcı saati $dt_r$ kadar ileriyse zaman etiketi $dt_r$ kadar büyük, pseudorange ise $c$ çarpı $dt_r$ kadar uzundur.
(18.18) eşitliğinde ikisi birbirini götürür. Saat ne kadar yanlış olursa olsun, gönderilme anı birkaç nanosaniyeye kadar doğru çıkar.

**Epokları hizalamak.** Aynı formül, bir ölçünün başka bir zaman etiketine nasıl taşınacağını da gösterir. $t_{\mathrm{tag}}$ yerine $t_{\mathrm{tag}}-\delta$ yazar, kod ile
fazı da aynı anda düzeltiriz:

```math
t_{\mathrm{tag}}'=t_{\mathrm{tag}}-\delta,\qquad P'=P-c\,\delta,\qquad \phi_j'=\phi_j-f_j\,\delta . \tag{18.19}
```

(18.18) ile verilen gönderilme anı aynı kalır. Yeni bir şey ölçülmedi, hiçbir şey enterpole edilmedi. Yalnızca aynı ölçüyü, başka bir miktar kadar yanlış olan bir saatle ifade
ettik: $dt_r'=dt_r-\delta$. $\delta=-0.004$ s ile 10:00:00.996 etiketi 10:00:01.000 olur ve epokun artık base dosyasında bir eşi vardır.

Bunun *yapmadığı* bir şey var: Anteni taşımaz. Ölçü, yeni etiketin söylediğinden 4 ms önce yapılmıştır. 20 m/s ile giden bir araba bu sürede 8 cm yol almıştır ve konum, ölçünün
gerçekten yapıldığı ana aittir. Uydular da hareket etmiştir, ama bunu (18.18) hesaba katar. Base'in saati ve atmosferi 4 ms sonraki bir ana aittir, bunun önemi yoktur. Daha
büyük farklarda ise vardır: Yarım saniyelik bir kayma, iki alıcının gerçekten farklı zamanlarda ölçtüğü anlamına gelir. O zaman base ölçülerini *enterpole etmek* gerekir, bu da
artık kesin değildir. Yaklaşık 50 ms'nin üzerindeki farklar etiket değiştirerek giderilmemelidir.

**Daha seyrek ölçen bir base istasyonu.** Arabadaki alıcı saniyede beş epok kaydeder, base istasyonu bir, hatta 30 saniyede bir epok. Fazın kendisini enterpole etmek boşunadır: saniyede yüzlerce metre
değişir, üstelik doğrusal da değil. Ama base istasyonu bilinen bir yerde durmaktadır, bu yüzden değişimin büyük bölümü hesaplanabilir. Ölçüsünden uzaklık, uydu saati ve troposfer çıkarıldıktan sonra kalan küçüktür ve yavaş değişir.
Bu kalan enterpole edilir, sonra istenen anın uzaklığı, saati ve troposferi yeniden eklenir. Bunu, gerçekten her saniye kayıt yapan ve sonradan seyreltilen bir istasyonla sınadık: 5 s'de bir kayıt
yapıyorsa hesaplanan fazların hatası 1 ila 3 mm, 30 s'de bir kayıt yapıyorsa 4 ila 5 mm'dir. Gerçek zamanda base istasyonunun bir sonraki epoku henüz bilinmez. Son kalanı olduğu gibi kullanmanın bedeli en çok 5 s sonra 3 ila 6 mm,
en çok 30 s sonra 12 ila 30 mm'dir.

İki tuzak vardır: İki epok arasındaki bütün hesaplar aynı navigasyon mesajını kullanmalıdır, çünkü yeni bir mesaj yörüngeyi ve saati desimetrelerce değiştirir. Base istasyonunun cycle slip'i de enterpolasyondan önce
bulunmalıdır, yoksa enterpolasyon onu birçok küçük adımın içine gizler.

## 18.11 Hareket eden rover

**Kodun ağırlığı.** Açık arazide kodun hataları birkaç desimetredir ve çabuk değişir. Şehirde duvarlardan gelen yansımalar daha güçlüdür, saniyelerce sürer
ve bazen doğrudan sinyal tamamen kaybolur. Filtre hâlâ 0.3 m'lik bağımsız gürültü varsayıyorsa float çözüm kendine gereğinden fazla güvenir ve yanlış tam sayılar ratio
testini geçer. Bu, [17.10 kısmında](17-integer-ambiguities.md) anlatılan mekanizmadır. pygnsslab ile bir araba sürüşünde ölçülen: 0.3 m ile on dakikalık bir
dönemdeki 600 epokun 91'i yanlış tam sayılara sabitlendi; 1 m ile bu sayı 4 oldu. Büyük değer ilk fixed çözümü geciktirir. Gerçekçi bir modelin bedeli budur.

**Daha çok epok, daha çok bilgi değildir.** Kalman filtresi, bir epokun hatalarının bir önceki epokun hatalarından haberi olmadığını varsayar. Bir duvardan gelen yansıma ise bir saniyede kaybolmaz. Austin'deki bir sürüşte kod
hatalarının korelasyonu bir saniye sonra 0.92, beş saniye sonra hâlâ 0.62 idi. Filtre aynı hatayı beş kez sayar ve ona beş kat fazla inanır. Bunun sonucu ilk bakışta tuhaftır: beş epoktan yalnız biri kullanıldığında fixed
epokların oranı %61'den %67'ye *yükseldi*. Veri atmak yerine, korelasyon süresi $\tau_e$ içindeki bütün epoklara tek bir epokun ağırlığı paylaştırılabilir. Aralık $\Delta t$ bundan kısaysa varyansları $\tau_e/\Delta t$ ile
çarpılır. Kod ve faz için 5 s alınınca epokların %71'i fixed oldu. Outlier testi ise tek bir epokun varyansıyla çalışmaya devam etmelidir: bir hata, daha uzun sürdüğü için büyümez.

**Araba sıçrayamaz.** Şimdiye kadar konum her epokta yeniden bilinmez sayıldı, sanki rover her yerde olabilirmiş gibi. Araba söz konusuysa bu, eldeki bilgiyi boşa harcamaktır: hızı bir saniyede birkaç metre/saniye değişir,
daha fazla değil. Filtrede bu bilgi, konumu, hızı ve ivmeyi birlikte taşıyan bir hareket modeli olur. İvme, (18.15)'teki iyonosfer gibi bir Gauss-Markov sürecidir: rastgeledir, ama birkaç saniye içinde yavaş yavaş değişir
([Singer, 1970][singer-1970]). Model, daha hiçbir uydu gözlenmeden bir sonraki konumu ne kadar iyi bilir?

```python
def predicted(dt, sigma_a=1.5, tau=3.0, sigma_x=0.01):
    """Standard deviation [m] of one coordinate at the next epoch, if all positions before are known to sigma_x."""
    a, e = 1 / tau, np.exp(-dt / tau)
    Phi = np.array([[1, dt, (a * dt - 1 + e) / a ** 2], [0, 1, (1 - e) / a], [0, 0, e]])
    s = (np.arange(1000) + 0.5) / 1000 * dt                                  # noise that enters s seconds before the end
    G = np.stack([(a * s - 1 + np.exp(-a * s)) / a ** 2, (1 - np.exp(-a * s)) / a, np.exp(-a * s)])
    Q = 2 * a * sigma_a ** 2 * (G @ G.T) * dt / 1000
    P = np.diag([100.0, 100.0, sigma_a ** 2])
    for _ in range(300):
        P = Phi @ P @ Phi.T + Q
        ahead = np.sqrt(P[0, 0])
        P = P - np.outer(P[:, 0], P[0]) / (P[0, 0] + sigma_x ** 2)
    return ahead


for dt in (0.1, 0.2, 1.0, 5.0):
    print(f"next epoch after {dt:.1f} s: position known to {100 * predicted(dt):6.1f} cm")
```

```text
next epoch after 0.1 s: position known to    1.8 cm
next epoch after 0.2 s: position known to    3.4 cm
next epoch after 1.0 s: position known to   70.1 cm
next epoch after 5.0 s: position known to 2288.1 cm
```

Her şeyi aralık belirler. Saniyede beş epokta tahmin, 19 cm'lik dalga boyundan çok daha iyidir. Bir köprü bütün sinyalleri kısa süre keserse tam sayılar köprünün ardındaki ilk epokta yeniden bulunur; bir cycle slip ya da yansımış bir
kod da kendini ele verir. Saniyede bir epokta tahmin, açık alandaki iyi bir alıcının kodundan kötüdür, ama yüksek binaların arasında yine de işe yarar. 30 s'de ise hiçbir değeri yoktur. Bir ataletsel algılayıcı
([25. bölüm](25-inertial-sensors.md)) aynı işi bu sınır olmadan yapar, çünkü ivmeyi varsaymaz, ölçer.

**Tam sayılarla devam etmek.** Bir epokun tam sayıları yalnız o epok için kullanılabilir; filtre float ambiguity'lerini korur. Ya da filtre onları devralır ve o andan sonra ambiguity'leri birkaç milimetreyle bilir ("fix and hold"). O zaman
tek tek kötü epoklar zarar vermez: geriye kalan fazlar hemen kesin uzaklıklardır. Tehlikesi açıktır. Yanlış tam sayılar da devralınır ve filtre onlara inanır. İki önlem işe yarar: Tam sayılar bir süre kesintisiz kabul edilmiş olmalıdır; ayrıca her
epokta üzerlerine biraz gürültü eklenir, böylece filtre onlardan yeniden ayrılabilir. Austin'deki sürüşte 5 s'lik bekleme süresi yanlış epokların sayısını 496'da 3'ten 16'ya çıkardı. 30 s ile bu sayı yine 3 kaldı ve epokların
%73 yerine %76'sı fixed oldu.

**Smoothing.** Sürüş bittikten sonra veri geriye doğru da işlenebilir ([5. bölüm](05-kalman-filter.md)). İleri yönlü filtrede iki dakika sonra çözülen bir
ambiguity ancak o andan sonra işe yarar. Smoothing uygulanmış durumlarda ise arkın başından beri bilinir ve önceki epoklar da çözülebilir. Bu yüzden tam sayılar, her
epokun smoothing uygulanmış durumundan yeniden çözülür. pygnsslab ile ölçülen: konumu bilinen dört istasyon, hareket ediyorlarmış gibi, base'den 23 ila 71 km
uzakta, iki saatlik pencerelerle işlendi.

| | tüm epoklar, RMS doğu / kuzey / yukarı [mm] | fixed epoklar | fixed epoklar, RMS doğu / kuzey / yukarı [mm] |
|---|---:|---:|---:|
| filtre | 25.5 / 20.6 / 57.3 | %87.8 | 4.3 / 5.7 / 15.1 |
| smoothing | 4.2 / 5.7 / 13.6 | %100.0 | 4.2 / 5.7 / 13.6 |

Fixed epokların kendisi pek iyileşmez. Kazanç şudur: İlk dakikalar ve her kesintiden sonraki dakikalar da geri kalanlar kadar iyi olur. Şehir içindeki bir araba
sürüşünde fixed epokların payı %34'ten %46'ya çıktı; ama başka bir programın sonucundan 5 cm'den fazla ayrılan fixed epokların payı da %1.2'den %3.0'a yükseldi. Smoother,
ambiguity'leri verinin kötü olduğu yerlere de taşır.

**Fixed çözüm her zaman bir konum demek değildir.** Bilinen tam sayılar fazları hassas uzaklıklara çevirir. Ama uyduların yerini tutmazlar. Üç koordinat için en az üç ikili
fark gerekir. Tek uydu sisteminde bu dört uydu demektir. Her birinin kendi saat farkı olan iki uydu sisteminde ise her sistemden ikişer uydu yalnızca birer fark
verir ve dört uydu yetmez.

```python
def position_sigma(sats, systems):
    """3-D standard deviation [m] of one epoch with known integers; one clock difference per constellation."""
    clocks = np.array([[float(s == g) for g in sorted(set(systems))] for s in systems])
    H = np.hstack([-u[sats], clocks])
    if np.linalg.matrix_rank(H) < H.shape[1]:
        return np.inf
    N = H.T @ np.diag(1.0 / (var[sats] * s_phase ** 2 / 2.0)) @ H             # two frequencies
    return np.sqrt(np.trace(np.linalg.inv(N)[:3, :3]))


for text, sats, systems in (("8 satellites, 1 constellation ", range(8), "GGGGGGGG"), ("4 satellites, 1 constellation ", [0, 1, 3, 5], "GGGG"),
                            ("5 satellites, 2 constellations", [0, 1, 3, 5, 2], "GGGEE"), ("4 satellites, 2 constellations", [0, 1, 3, 5], "GGEE")):
    print(f"{text}: {position_sigma(list(sats), systems):.3f} m")
```

```text
8 satellites, 1 constellation : 0.012 m
4 satellites, 1 constellation : 0.022 m
5 satellites, 2 constellations: 0.020 m
4 satellites, 2 constellations: inf m
```

Smoothing ile bu gerçek bir tuzaktır: Bir arkın tam sayıları sonraki epoklardan bilinir, yalnızca dört uydunun izlendiği bir tünel çıkışında bile. Araba sürüşünde böyle
epoklar 17 m hatalıydı: Tam sayılar biliniyordu, durum "fixed" görünüyordu, ama konum belirlenmemişti. Çare, konumun kendi standart sapmasına bir sınır koymaktır, örneğin
10 cm.

## 18.12 Antenler, alıcılar, gelgitler

**Antenler.** Bir antenin elektriksel merkezi tek bir nokta değildir; konumu L1 ile L2 arasında ve uydunun yönüne göre değişir ([11. bölüm](11-antennas.md)). İki istasyon aynı
tip anteni kullanıyor ve antenler aynı yöne bakıyorsa etki kısa mesafede yok olur. Tipler farklıysa baz ne kadar kısa olursa olsun yok olmaz ve çoğu yüksekliğe
gider; orada bir santimetre ya da daha büyük hatalar olabilir. Bu yüzden kalibrasyonlar iki uçta da uygulanmalıdır. Antenlerin nokta işaretlerinden yüksekliği de iki uçta doğru
olmalıdır. Uygulamada en sık görülen kaba hata budur ve tek bir bazda hiçbir istatistik testi onu bulamaz.

**Farklı marka alıcılar.** Bias'ları farklıdır, ama bir gruptaki bütün uydularda ortaktır ve ikili farkta yok olur. Bu, uyduları kodla ayıran (CDMA) uydu
sistemleri için geçerlidir. GLONASS'ta bias'lar uydunun frekansına bağlıdır ([20. bölüm](20-glonass.md)).

**Katı Yer gelgitleri.** Yer 20 ya da 30 cm'ye kadar yükselip alçalır, ama komşu noktalarda neredeyse aynı miktarda. Geriye ne kadar kalır? Tek bir gök cisminin gelgiti
$u=H(\frac32\cos^2\psi-\frac12)$ biçimindedir; $\psi$, istasyon ile Ay'ın altındaki nokta arasındaki açıdır ([12. bölüm](12-tides.md)). Bunun eğimi şöyledir:

```math
\left|\frac{1}{R}\frac{du}{d\psi}\right|=\frac{3H}{2R}\,|\sin2\psi|\le\frac{3H}{2R}. \tag{18.20}
```

Ay için $H=0.22$ m ile bu $5\times10^{-8}$ eder, Güneş'le birlikte $7.5\times10^{-8}$ değerine kadar çıkar: 20 km'de 1.5 mm, 100 km'de 7 mm. Yaklaşık 10 km'nin altında gelgitler
ihmal edilebilir; daha uzun bazlarda düzeltme iki istasyona da uygulanmalıdır.

**Phase wind-up** antenleri paralel olan iki alıcı arasında yok olur. Rover'ın anteni düşey ekseni etrafında dönerse bütün fazları aynı açı kadar değişir ve bu, saate
gider. Uzun bazlarda antenler paralel değildir, çünkü Dünya eğridir ([Wu vd., 1993][wu-1993]). Kalan etki küçüktür: [11. bölümdeki](11-antennas.md) formüllere göre, bütün
uydularda ortak olan kısım saate gittikten sonra L1'de 100 km için milimetrenin onda birkaçı, 1000 km için en çok 3 mm kalır.

## 18.13 Ne kadar doğruluk beklenir

pygnsslab ile ölçülen: koordinatları bilinen istasyon çiftleri, 24 saat, yayın yörüngeleri, güneş maksimumuna yakın. *Statik* bütün günden elde edilen tek konumdur,
*kinematik* ise anten hareket ediyormuş gibi işlenen epokların RMS değeridir.

| uzunluk | statik, fark doğu / kuzey / yukarı [mm] | kinematik, RMS doğu / kuzey / yukarı [mm] | fixed epoklar |
|---:|---:|---:|---:|
| 1.6 m | 0.4 / 1.0 / -1.5 | 1.3 / 1.8 / 3.3 | %100 |
| 18.8 m (yalnız GPS) | 0.2 / 0.5 / 1.5 | 1.7 / 2.2 / 4.2 | %100 |
| 84 m (iki farklı anten tipi) | -1.9 / -1.1 / -7.9 | 2.1 / 2.2 / 8.8 | %100 |
| 142 m | 2.8 / 2.5 / 1.5 | 3.1 / 2.8 / 3.2 | %100 |
| 2.1 km | 4.2 / 1.8 / -6.2 | 8.6 / 6.0 / 18.2 | %100 |
| 4.5 km | -1.3 / -0.6 / -1.8 | 4.9 / 6.4 / 15.1 | %99.7 |
| 9.6 km | -0.2 / -1.0 / -6.1 | 5.0 / 5.7 / 14.5 | %99.7 |
| 42.1 km (yalnız GPS) | -1.5 / 1.9 / -0.9 | 6.6 / 10.6 / 21.4 | %97 |

Tablo kuramın öngördüğünü gösteriyor. Birkaç metrede sınırı fazın gürültüsü ve multipath'i belirler; yükseklik yatay konumdan iki üç kat daha kötüdür. İlk kilometrelerden
sonra gürültü üç kat büyür, çünkü iyonosferin kestirilmesi gerekir (18.14). Bundan sonra, tam sayılar bulunduğu sürece, uzunluğun etkisi azdır. Üçüncü satır iki farklı antenin
yüksekliğe etkisini gösteriyor. İki alıcı *aynı* antene bağlandığında (*sıfır baz*, zero baseline) fark 0.1 mm çıktı: Bu yalnızca alıcıların gürültüsüdür. Geri kalan her
şey antenlerden ve çevrelerinden gelir.

Statik bazların formal standart sapmaları fazla küçüktür. Her biri dört saatlik 30 bazdan oluşan bir ağda, gerçek farklarla uyuşmaları için 2.7 ile çarpılmaları
gerekti. Böyle bir çarpanın nasıl bulunacağını [22. bölüm](22-network-adjustment.md) gösteriyor.

## 18.14 Tek frekanslı alıcılar

Basit alıcılar yalnızca L1 ve E1 gözler. Bu bölümdeki her şey geçerliliğini korur, ama ikinci frekansla birlikte üç şey yitirilir: aynı uzaklık için ikinci tam sayı, cycle
slip'leri gösteren kombinasyon ve iyonosferi ölçme olanağı.

**Tam sayılar.** 18.6 kısmı sekiz uydulu tek epok için %10 başarı oranı vermişti. İki şey yardımcı olur. $m$ epok boyunca ambiguity'ler aynı kalır; bu yüzden koddan
devraldıkları gürültü, rover hareket etse bile $\sigma_P/\sqrt m$ değerine iner. (Yansımalar dakikalarca sürer; bu nedenle $m$ bütün epokları değil, bağımsız olanları
sayar.) İkinci bir uydu sistemi de ölçü sayısını ikiye katlar, ama koordinat sayısını katlamaz. İkisini de hesaplıyoruz. İkinci uydu sistemi için birincisini 22°
döndürüyoruz.

```python
def one_frequency(constellations=1, epochs=1, sigma_i=0.0, bands=1):
    """Success rate, and formal precision [mm] of an epoch with known integers."""
    blocks, weights, n_amb = [], [], 7 * bands * constellations
    m = np.concatenate([mu[:bands], -mu[:bands]])                                # code +, phase -
    for g in range(constellations):                                              # each has its own reference satellite
        turn = np.radians(22.0 * g)
        ug = u @ np.array([[np.cos(turn), -np.sin(turn), 0], [np.sin(turn), np.cos(turn), 0], [0, 0, 1]])
        amb = np.zeros((7 * bands, n_amb))
        amb[:, 7 * bands * g:7 * bands * (g + 1)] = np.kron(np.diag(lam[:bands]), np.eye(7))
        blocks.append(np.hstack([np.vstack([-D @ ug] * 2 * bands), np.vstack([np.zeros_like(amb), amb])]))
        noise = np.diag([s_code ** 2 / epochs] * bands + [s_phase ** 2 / epochs] * bands)
        weights.append(np.linalg.inv(np.kron(noise, D @ np.diag(var) @ D.T) + sigma_i ** 2 * np.kron(np.outer(m, m), D @ D.T)))
    Q = np.linalg.inv(sum(A.T @ W @ A for A, W in zip(blocks, weights)))
    fixed = Q[:3, :3] - Q[:3, 3:] @ np.linalg.solve(Q[3:, 3:], Q[3:, :3])
    return bootstrap_success_rate(Q[3:, 3:]), 1000 * np.sqrt(np.diag(fixed))


print("success rate        epochs:     1      4     16     64")
for text, constellations in (("8 satellites ", 1), ("16 satellites", 2)):
    print(f"{text}                ", " ".join(f"{one_frequency(constellations, m)[0]:6.3f}" for m in (1, 4, 16, 64)))
```

```text
success rate        epochs:     1      4     16     64
8 satellites                   0.102  0.759  0.999  1.000
16 satellites                  0.956  1.000  1.000  1.000
```

Sekiz uyduyla on kadar bağımsız epok gerekir, on altı uyduyla birkaç tane yeter. Tek frekansın her şeyden çok ikinci bir uydu sistemine ihtiyaç duymasının nedeni budur. İki uydu
sistemiyle basit bir alıcı, iki frekanslı ama yalnız GPS kullanan bir alıcıya yaklaşır ([Odolinski ve Teunissen, 2017][odolinski-teunissen-2017], GPS ve BeiDou için).

**İyonosfer.** İki frekansta $\sigma_I=kb$ koşulu, sonunda gerek kalmayan bir yardımcıydı: Uzun bazlarda fixed çözüm ionosphere-free çözüme dönüşür (18.14). Tek frekansta ise
veride gecikmeyi uzaklıktan ayıran hiçbir şey yoktur. Bilinen tam sayılar $L_1=g-I$ verir ve $I$ hakkında bildiğimiz tek şey bu koşuldur:

```math
\sigma_g^2=\sigma_L^2+\sigma_I^2=\sigma_L^2+(k\,b)^2 . \tag{18.21}
```

Bunu (18.13) ile karşılaştırın. Orada hassasiyetin kötüleşmesi bir sınırda durur, burada durmaz.

```python
print("sigma_I [mm]   one frequency: success, E N U [mm]       two frequencies: E N U [mm]")
for sigma_i in (0.0, 0.003, 0.01, 0.03, 0.1):
    (rate, one), (_, two) = one_frequency(2, 16, sigma_i), one_frequency(2, 16, sigma_i, bands=2)
    print(f"{1000 * sigma_i:9.0f} {rate:18.3f}   {one[0]:5.1f} {one[1]:5.1f} {one[2]:5.1f} {two[0]:19.1f} {two[1]:5.1f} {two[2]:5.1f}")
```

```text
sigma_I [mm]   one frequency: success, E N U [mm]       two frequencies: E N U [mm]
        0              1.000     1.3   1.1   2.6                 0.9   0.8   1.8
        3              1.000     2.1   1.8   4.2                 2.0   1.8   4.0
       10              0.998     4.9   4.7  10.4                 3.3   2.8   6.7
       30              0.276    13.7  13.4  29.1                 3.8   3.1   7.5
      100              0.000    37.8  34.8  78.3                 3.9   3.1   7.6
```

**Demek ki tek frekansta "fixed" iyonosfer hakkında hiçbir şey söylemez.** Tam sayılar doğru, konum ise santimetrelerce yanlış olabilir. Üstelik işin sistematik bir yanı da
vardır. 18.4 kısmı, her yerde aynı olan bir iyonosferin bile baz uzunluğunu her TECU için 0.05 ile 0.06 ppm arası kısalttığını göstermişti; bu, 40 TECU'luk bir günde 10 km'de 2 cm eder. Sıfır
çevresinde gecikmeler bekleyen bir model bunu bilemez. Global bir harita ise bilir: Küçük dalgaları içermez, ama elektron içeriğini ve bunun yüzlerce kilometredeki eğimini
içerir. Haritanın iki istasyon arasındaki farkı ölçülerden çıkarılırsa her yerde aynı olan kısım yok olur ve koşul sıkılaştırılabilir, çünkü artık yalnızca geri kalanı
tanımlaması gerekir.

**Cycle slip'ler.** Eksik kalan kombinasyonun yerini fazların iki epok arasındaki değişimi alır: Slip yoksa bütün uydulardaki değişimler, saatin tek bir değişimiyle ve rover hareket
ediyorsa üç koordinatın değişimiyle uyuşur ([14. bölüm](14-data-quality.md)). Bir bazda bu test alıcılar arası tekli farklara uygulanır. Böylece tek alıcıdakinden daha keskin olur,
çünkü iyonosferdeki ve uydu saatlerindeki değişimler birbirini götürür.

**pygnsslab ile ölçülen.** 15 sabit istasyon çifti, hiçbir ön bilgi olmadan başlayan iki saatlik 224 oturum, yalnızca L1 ve E1, gecikmeler global haritadan, geri kalan için
$k$ = 1.5 mm/km:

| uzunluk | statik: 5 / 10 / 20 / 60 min sonra fixed [%] | statik, 2 saat sonra, RMS doğu / kuzey / yukarı [mm] | hareketliymiş gibi, fixed epokların RMS değeri [mm] |
|---|---:|---:|---:|
| 3 km'ye kadar | 94 / 96 / 99 / 100 | 2 / 7 / 8 | 3 / 8 / 11 |
| 3 ile 10 km arası | 34 / 88 / 100 / 100 | 4 / 5 / 11 | 6 / 7 / 17 |
| 11 km | 0 / 25 / 100 / 100 | 5 / 4 / 15 | 9 / 9 / 26 |
| 19 ile 24 km arası | 0 / 0 / 0 / 80 | 52 / 30 / 81 | 13 / 24 / 48 |

Birkaç dakika beklenebiliyorsa on kilometreye kadar tek frekans yeterlidir. (İki frekansla statik oturumlar 3 ile 10 km arasında 2 / 2 / 7 mm, son satırdaki uzunluklarda
4 / 7 / 19 mm ile biter.) Son satırda da oturumlar fixed olur, ama on oturumdan biri 3 cm'den fazla hatalıdır; manyetik ekvatora yakın Guam adasında hata
desimetreleri bulur. İşte bu (18.21) formülüdür. Harita kullanılmayınca 22 km'lik bir bazın doğu bileşenindeki hata 13 mm yerine 35 mm oldu, yani uzunluğunun yaklaşık 1.5 ppm'i.

## 18.15 Bir araçta iki anten: heading

Bir arabanın tavanına, biri önde biri arkada iki anten koyun. Aralarındaki vektör ötekiler gibi bir bazdır, yalnız base de hareket eder. Vektörün yönü, arabanın baktığı
yöndür; buna heading denir. Pusula manyetik alana, ardışık konumlardan bulunan rota ise harekete muhtaçtır. İki anten ikisine de ihtiyaç duymaz
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 27. bölüm).

**Base nerede?** Bunu ancak kendi kodundan, birkaç metreden daha iyi olmayan bir doğrulukla biliyoruz. Bu yeter mi? Cevabı 18.3 kısmı vermişti: Base'deki $\delta$ hatası
vektörü yaklaşık $\delta b/\rho$ kadar değiştirir. 5 m hata, 10 m'lik bir vektör ve uydulara 20 000 km uzaklık için bu 2.5 mikrometredir. Yani aracın konumu kabaca biliniyor
olabilir, vektör yine de milimetresine kadar doğrudur. Yörüngeler ve atmosfer tamamen yok olur.

**Açılar.** Arka antenden ön antene giden vektörün bileşenleri $E,N,U$ olsun. Kuzeyden doğuya doğru sayılan yön açısı *heading* $\psi$ ve boyuna eğim açısı
*pitch* $\theta$ şöyledir:

```math
\psi=\mathrm{atan2}(E,N),\qquad \theta=\arcsin\frac{U}{b}. \tag{18.22}
```

Vektörün yana doğru $\sigma_H$ hatası onu $\sigma_H/b$ kadar döndürür, düşey $\sigma_U$ hatası ise eğimini değiştirir:

```math
\sigma_\psi=\frac{\sigma_H}{b\cos\theta},\qquad \sigma_\theta\approx\frac{\sigma_U}{b}\qquad\text{(radyan)}. \tag{18.23}
```

Vektörün hatası uzunluğuna bağlı değildir. Bu yüzden açılar antenler arasındaki mesafeyle orantılı olarak iyileşir. Yana 2 mm ve yükseklikte 4 mm ile:

```python
for b in (0.3, 1.0, 3.0, 10.0):
    print(f"{b:4.1f} m: heading {np.degrees(0.002 / b):.3f} deg, pitch {np.degrees(0.004 / b):.3f} deg")
```

```text
 0.3 m: heading 0.382 deg, pitch 0.764 deg
 1.0 m: heading 0.115 deg, pitch 0.229 deg
 3.0 m: heading 0.038 deg, pitch 0.076 deg
10.0 m: heading 0.011 deg, pitch 0.023 deg
```

Tek bir vektörün iki açısı vardır. Vektörün kendisi *etrafındaki* dönme, yani arabanın roll açısı (yana yatması), onu değiştirmez. Duruşun (attitude) tamamı için aynı doğru üzerinde
olmayan üçüncü bir anten gerekir.

**İki alıcı aynı anda ölçmez.** 18.10 kısmı bunu uydular açısından ele almıştı. Şimdi base de hareket ediyor. Rover base'den $\delta t$ kadar sonra ölçerse araç bu arada yol
almıştır ve vektör bu yolu da içerir:

```math
\mathbf b_{\text{ölçülen}}=\mathbf b+\mathbf v\,\delta t. \tag{18.24}
```

Basit alıcılarda görülen 4 ms ve 20 m/s ile bu 8 cm eder. Antenler arka arkaya duruyorsa vektör uzar, heading doğru kalır. Yan yana duruyorlarsa heading
$\arctan(0.08/1)=4.6°$ yanlış olur. Zaman farkı kod çözümlerinin iki alıcı saatinden, hız ise Doppler ölçülerinden ([13. bölüm](13-single-point-positioning.md)) bilinir ve bu terim
çıkarılabilir. Geriye kalan 0.1 m/s'lik bir hız hatası 0.4 mm bırakır.

**Uzaklık bilinir.** İki antenin arasındaki $\ell$ uzaklığı şerit metreyle ölçülebilir. Bu güçlü bir bilgidir. Tam sayı adaylarına ait bütün vektörlerden yalnızca ucu $\ell$ yarıçaplı
bir kürenin üzerine düşenler mümkündür. Tam sayı aramasına böylece bir terim daha eklenir. Kesin kuramda ([Teunissen, 2006][teunissen-2006]; [Teunissen, 2010][teunissen-2010]) bu
terim, vektörün bu küreye olan ve kendi kovaryans matrisiyle ölçülen uzaklığıdır. Biz yalnızca uzunlukları karşılaştıran daha basit bir biçim kullanıyoruz:

```math
\min_{\mathbf z}\ (\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)+\frac{\big(|\check{\mathbf b}(\mathbf z)|-\ell\big)^2}{\sigma_\ell^2+\sigma_{\check b}^2}, \tag{18.25}
```

Burada $\check{\mathbf b}(\mathbf z)$, $\mathbf z$ tam sayılarına ait fixed vektördür. İkinci terim $\mathbf z$ cinsinden karesel değildir, bu yüzden doğrudan aranamaz. Ama olağan aramanın en
yakın adayları birer birer alınıp bu terim eklenebilir. Bunu en zor durumla sınıyoruz: bir epok, bir frekans, sekiz uydu:

```python
def compass(size, trials=300, candidates=300, sigma=0.005):
    """Share of right integers without and with the known distance."""
    rng = np.random.default_rng(3)
    A = np.vstack([np.hstack([-D @ u, np.zeros((7, 7))]), np.hstack([-D @ u, lam[0] * np.eye(7)])])
    V = D @ np.diag(var) @ D.T
    W = np.linalg.inv(np.block([[s_code ** 2 * V, 0 * V], [0 * V, s_phase ** 2 * V]]))
    Q = np.linalg.inv(A.T @ W @ A)
    G = Q[:3, 3:] @ np.linalg.inv(Q[3:, 3:])
    precision = np.trace(Q[:3, :3] - G @ Q[3:, :3]) / 3
    plain = known = 0
    for _ in range(trials):
        azimuth = rng.uniform(0, 2 * np.pi)
        b = size * np.array([np.sin(azimuth), np.cos(azimuth), 0.0])
        e = rng.normal(size=(8, 2)) * np.sqrt(var)[:, None] * [s_code, s_phase]
        y = np.concatenate([D @ (-u @ b + e[:, 0]), D @ (-u @ b + e[:, 1])])                     # the true integers are zero
        x = Q @ A.T @ W @ y
        z, cost = lambda_search(x[3:], Q[3:, 3:], candidates)
        vectors = x[:3] - (x[3:] - z) @ G.T
        total = cost + (np.linalg.norm(vectors, axis=1) - size) ** 2 / (sigma ** 2 + precision)
        plain += not z[0].any()
        known += not z[np.argmin(total)].any()
    return plain / trials, known / trials


for size in (0.5, 1.0, 3.0):
    without, with_length = compass(size)
    print(f"antennas {size:.1f} m apart: right integers without the distance {without:.0%}, with it {with_length:.0%}")
```

```text
antennas 0.5 m apart: right integers without the distance 12%, with it 90%
antennas 1.0 m apart: right integers without the distance 12%, with it 84%
antennas 3.0 m apart: right integers without the distance 12%, with it 76%
```

Uzaklık kullanılmayınca sekiz epoktan birinde tam sayılar doğrudur. Kullanılınca dörtte üçten fazlasında doğru çıkar. Mesafe ne kadar kısaysa o kadar çok yardımcı olur, çünkü küçük
bir kürede yalnızca az sayıda vektöre yer vardır.

**pygnsslab ile ölçülen.** Aralarındaki vektör bilinen komşu sabit istasyonlar, ikisi de hareket ediyormuş gibi işlendi:

| duran sabit istasyon çiftleri, ikisi de hareket ediyormuş gibi işlendi | mesafe | heading, RMS | pitch, RMS |
|---|---:|---:|---:|
| en kısa ikisi (geliştirme sırasında kullanıldı) | 1.6 ve 1.8 m | 0.05 ile 0.06° arası | 0.13 ile 0.16° arası |
| WTZA - WTZR | 3.1 m | 0.03° | 0.07° |
| GOP6 - GOPE | 4.1 m | 0.01° | 0.03° |
| DELF - DLF1 | 14.3 m | 0.004° | 0.009° |
| 14 çiftin en kötüsü, WUH2 - WUHN | 3.9 m | 0.07° | 0.16° |

4.1 m ve 3.9 m'lik satırlar yerin etkisini gösteriyor: Mesafeler neredeyse aynı, hatalar arasında ise beş kat fark var. Tek frekans, yalnız GPS ve altı uyduyla ambiguity'ler epokların
%70'inde çözülüyor, ilk kez 11 dakika sonra; antenler arasındaki uzaklık bilinince ilk epoktan başlayarak %91'inde.

Virajlı bir simülasyon sürüşünde (15 m/s, gerçek ölçüler aralarında 1 m olan iki antene taşındı) heading 0.07°, pitch 0.15° doğrulukla bulunuyor. Alıcılardan biri ötekinden 4 ms sonra
ölçer ve antenler yan yana durursa heading 3.4° yanlış olurdu; düzeltmeyle doğruluk 0.08° oluyor.

Gerçek hareket: moving base olarak bir araba, rover olarak duran bir istasyon, şehir içinde 50 dakika. Ambiguity'leri fixed olan 1019 epokun hepsinde vektör, aynı verinin olağan
bazıyla uyuşuyor (farkların medyanı 0.04 mm, en büyüğü 8.5 mm). İstasyon arabadan 0.84 ms sonra ölçüyordu; bu süre için düzeltme yapılmasaydı farkların medyanı 7 mm olurdu.

## 18.16 Sık yapılan hatalar

* **Base konumunun yanlış ya da yaklaşık olması.** Rover hatayı olduğu gibi devralır, çözüm ise yine "fixed" der.
* **Farklı referans çerçeveleri.** Base'in koordinatları ulusal ETRS89 sistemindeyse, yayın yörüngeleri WGS 84'e ait olsa da rover'ınkiler de o sistemde çıkar. Çoğu zaman istenen
  de budur, ama bunu bilmek gerekir ([3. bölüm](03-coordinates.md)).
* **Köşegen ağırlık matrisiyle ikili farklar.**
* **Sinyalleri karıştırmak.** Farklı sinyallerle izlenen uydular arasındaki farklar alıcı bias'larını içerir.
* **Eksik anten tipi ya da anten yüksekliği.** Sonuç, yanlış noktanın hassas konumudur.
* **Çözüm fixed diye iyonosferi ihmal etmek.** Tam sayılar doğru olabilir, baz yine de 1 ila 2 ppm kısa çıkar.
* **Tek frekanslı uzun bir bazın fixed çözümüne güvenmek.** Tam sayıları doğru, konumu ise santimetrelerce hatalı olabilir.
* **Daha uzun demek yalnızca daha az doğru demek değildir.** Birkaç on kilometreye kadar asıl fark, işin daha uzun sürmesidir.
* **"Fixed" diye bir epoku iyi saymak.** Uydu sayısına ve standart sapmaya da bakın.

## Özet

* İki alıcı arasındaki fark uydunun saatini ve bias'larını, ikinci bir uyduya göre alınan fark da alıcılarınkini yok eder. İkili farkların ambiguity'leri tam sayıdır.
* Yörünge hatası $b/\rho$ oranında küçülür: 2 m hata km başına 0.1 mm verir.
* Base koordinatlarındaki hata rover'a olduğu gibi geçer; vektörün kendisi 20 km'de, her metre hata için yaklaşık 1 mm değişir.
* Her yerde aynı olan bir iyonosfer tek frekanslı bazları TECU başına yaklaşık 0.05 ppm kısaltır.
* İkili farklar ile saatleri kestirilen tekli farklar eşdeğerdir. Referans uydu ne konumu ne tam sayıları ne de ratio değerini etkiler.
* Kısa bazlarda iki frekanslı ve sekiz uydulu tek bir epok yeter. Gerçek veriyle yapılan örnek epok başına 1.5, 1.8 ve 4 mm veriyor.
* Ağırlıklı iyonosfer, $\sigma_I=kb$, kısa baz ($\sigma_L/\sqrt2$) ile ionosphere-free çözümü ($2.98\sigma_L$) tek modelde birleştirir.
* Tam sayıların ne kadar çabuk bulunacağını, atmosfer hakkında varsayılan şey belirler. Base istasyonu iyonosferin büyüklüğünü kendi fazlarından tahmin edebilir; troposfer modelleri ise birbirinden 5 ila 15 km uzaktaki
  istasyonlar arasında zenit gecikmesinin 10 mm'den azını açıkta bırakır.
* Komşu epokların hataları birbiriyle ilişkilidir. Bunu bilmeyen bir filtre yansımalara fazla güvenir.
* Bir hareket modeli arabanın bir sonraki konumunu 0.2 s sonrası için 3 cm, 1 s sonrası için ancak 70 cm doğrulukla tahmin eder. Bir süre kabul edilmiş tam sayılar filtrede tutulabilir; bunun riski yanlışlarının da tutulmasıdır.
* Tek frekansta tam sayılar için ikinci bir uydu sistemi gerekir ve "fixed" iyonosfer hakkında hiçbir şey söylemez: $kb$ hatası konumda kalır.
* Bir araçtaki iki anten, aralarında bir metre varken heading ve pitch açılarını 0.1 ile 0.2 derece arası doğrulukla verir; mesafe uzadıkça doğruluk aynı oranda artar. Aracın
  konumunun bilinmesi gerekmez, ama iki ölçü arasındaki süre ile hız bilinmelidir. Antenler arasındaki uzaklığın bilinmesi tam sayıları bulmaya yardım eder.
* Her alıcının ölçüleri, uyduların o alıcıya ait gönderilme anındaki konumlarıyla kullanılır. 4 ms en çok 3 m'ye karşılık gelir. Bir zaman etiketi, kod ve faz da onunla birlikte
  değiştirilirse değiştirilebilir: $P'=P-c\delta$, $\phi'=\phi-f\delta$.
* Doğru tam sayıları olan bir çözüm, ancak geometri yeterliyse bir konumdur.

## Alıştırmalar

**18.1** Bir yayın yörüngesi 1.5 m hatalı. Bir baza en çok zarar vermesi için hatanın hangi yönde olması gerekir? 5 km, 50 km ve 500 km'lik bazlarda tekli farktaki en büyük
hata ne kadardır? 500 km'de 1 mm için hangi yörünge doğruluğu gerekir?

**18.2** Dört uydunun tekli farkları $x_1,\dots,x_4$ birbirinden bağımsız ve $\sigma=4$ mm. Uydu 1'e göre ikili farkların kovaryans matrisini yazın. Bunları uydu 3'e göre farklara
çeviren $\mathbf M$ matrisini bulun, $\det\mathbf M=\pm1$ olduğunu gösterin ve yeni farkların kovaryans matrisini hesaplayın.

**18.3** Rover'ın saati 0.8 ms ileri, base'in saati tam doğru. Yazılım, base için hesapladığı uydu konumlarını rover için de kullanıyor. Tekli farklardaki hatalar ne kadar büyük
olabilir ve saat parametresi bunları neden soğuramaz?

**18.4** (18.13) eşitliğini (18.12)'den matris tersi lemmasıyla türetin ve iki sınır durumu bulun. $\mu=1.647$ ve $\sigma_L=3$ mm için hangi $\sigma_I$ değerinde $\sigma_g=\sigma_L$ olur?
Bu, 3 mm/km ile hangi baz uzunluğuna karşılık gelir?

**18.5** (Bilgisayar) `fit` fonksiyonunu kullanarak, bağıl zenit gecikmesindeki 1 mm hatanın, kestirilmediğinde yüksekliği ne kadar değiştirdiğini hesaplayın. (Kapanma hatası, 1 mm bölü
$\sin E$ kadardır.) 5°, 10°, 15° ve 30°'lik yükseklik açısı sınırlarını karşılaştırın.

**18.6** Rover'ın anten yüksekliği 1.050 m yerine 1.500 m girildi. Tam sayılara, ratio değerine, formal standart sapmaya ve koordinatlara ne olur? Hatayı ne ortaya çıkarırdı?

**18.7** (Bilgisayar) `one_epoch` fonksiyonunu yalnızca birinci frekansı kullanacak biçimde değiştirin. 360 epokun kaçı hâlâ doğrudur (hata 5 cm'nin altında)? Kaçı 3 eşiğiyle ratio testini
geçer ve bunların kaçı yanlıştır?

**18.8** (Bilgisayar) (18.19) eşitliğini gerçek veriyle sınayın: Rover'ın zaman etiketlerinden $\delta=4$ ms çıkarın, kodu ve fazı da düzeltin. Konumların 0.1 mm'den az değiştiğini gösterin.
Sonra yalnızca zaman etiketlerini değiştirin ve ne olduğuna bakın.

**18.9** Bir gemide omurgaya dik doğrultuda, aralarında 12 m olan iki anten var. Vektör yana 2 mm, yükseklikte 5 mm doğrulukla biliniyor. Heading ve roll ne kadar iyi bulunur?
Alıcılardan biri ötekinden 0.5 ms sonra ölçüyor ve bunu kimse fark etmiyor. Gemi 10 m/s ile ilerliyor. Heading hatası ne kadardır? Antenler omurga boyunca dursaydı ne kadar
olurdu?

## Nerede kullanılıyor

* `positioning/relative.py`: 18.8 kısmındaki filtreyle birlikte `relative` fonksiyonu. Uydu sistemi ve frekans başına bir saatle, tekli farklar üzerinde çalışır.
  `_Station.geometry` her alıcının uzaklıklarını, uyduların o alıcıya ait gönderilme anındaki konumlarıyla hesaplar. `ion_sigma`, `iono_sigma_ppm` = 3 (mm/km) ile
  (18.11) formülüdür; (18.15) Gauss-Markov sürecinde `iono_correlation_time` = 300 s kullanılır. İyonosfer 500 m'den uzun bazlarda, bağıl zenit gecikmesi 5 km'den ya da 200 m
  yükseklik farkından sonra kestirilir. `iono_sigma_ppm="auto"`, $k$'yı `atmosphere/gradients.py` (`delay_gradient`) ile ölçer ve tahminin iki katını alır; `iono_adaptive` onu fixed epoklardan öğrenir;
  `zwd_sigma=None` zenit gecikmesinin başlangıç değerini uzaklıktan alır (`zenith_delay_sigma`). Varsayılan ayarda bunlar kapalıdır: 3 mm/km ve 10 cm. `code_sigma` statik rover için 0.3 m, hareketli rover için 1 m'dir; `smoothing_fix_sigma` = 0.10 m, 18.11 kısmındaki sınırdır.
* `positioning/ambiguity.py`: `Resolver.fix_direct` (18.10) farklarını oluşturur. Referans, varyansı en küçük olan uydudur; en iyisi kadar iyi sayılabildiği sürece değiştirilmez,
  böylece önceki epokun tam sayılarıyla karşılaştırma yapılabilir.
* `io/rinex_obs.py`: `ObsData.align_epochs`, 50 ms ile sınırlanmış (18.19) işlemidir. `RelativeConfig(align_epochs=True)` bunu iki alıcıya da uygular. Hareketli rover'ın konumu
  o zaman da yeni zaman etiketine değil, ölçünün yapıldığı ana aittir (18.10 kısmı).
* `positioning/base_epochs.py`: base istasyonunun rover epokları için hesaplanan ölçüleri (18.10 kısmı), `RelativeConfig(base_epochs="interpolate")` ya da `"last"`. Varsayılan ayarda yalnızca iki dosyada da bulunan
  epoklar kullanılır. `error_correlation_time`, 18.11 kısmındaki $\tau_e$'dir ve varsayılan değeri 0'dır.
* `positioning/motion.py`: 18.11 kısmındaki hareket modeli, `RelativeConfig(smooth_motion=True)`; seçenekleri `MotionConfig` içindedir. `hold_time`, filtrenin tam sayılarla devam etmeye başlayacağı süredir. Varsayılan ayarda ikisi de
  kapalıdır.
* Basitleştirmeler: Phase wind-up modellenmez. İyonosfer gecikmesinin varyansı yükseklik açısına
  bağlı değildir.
* `RelativeConfig.single` tek frekans için ayarları içerir (18.14 kısmı): GPS ve Galileo, $k$ = 1.5 mm/km ve `ionex` olarak verilen iyonosfer haritası. Slip'leri
  `preprocess/cycle_slip.py` içindeki `time_difference_slips` bulur.
* `positioning/attitude.py`: `direction`, (18.23) yerine tam kovaryans matrisini kullanan (18.22) hesabıdır; `way_between` (18.24)'ün son terimi, `length_search` ise en yakın 60
  adayla (18.25) aramasıdır. Bunları `RelativeConfig(moving_base=True, baseline_length=...)` kullanır.
* Seçenekler ve ölçülen sayıların geldiği testler [kılavuzda](../../docs/guide/baselines.md), `studies/baselines`, `studies/single_frequency_baselines`, `studies/moving_base`, `studies/high_rate` ve `studies/city_integers` klasörlerindedir.

## Okuma önerileri

* [Schaffrin ve Bock (1988)][schaffrin-bock-1988]: ağırlıklı iyonosfer, bütün baz uzunlukları için tek bir yöntem.
* [Odijk ve Teunissen (2008)][odijk-teunissen-2008]: çok frekanslı tek baz modellerinin gücü.
* [Teunissen (2006)][teunissen-2006], [Teunissen (2010)][teunissen-2010]: uzunluğu bilinen bazda tam sayılar, iki antenli pusulanın kuramı.
* [Odolinski ve Teunissen (2017)][odolinski-teunissen-2017]: tek frekanslı ve iki uydu sistemli ucuz alıcıların bazları.
* [Teunissen (1995)][teunissen-1995]: tam sayı kestirimi, bazlar üzerinden anlatım.
* [Takasu ve Yasuda (2009)][takasu-yasuda-2009]: aynı iş için açık kaynaklı bir program.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: bağıl konum belirleme üzerine bölümler içeren el kitabı.

[counselman-gourevitch-1981]: appendix-e-bibliography.md#counselman-gourevitch-1981
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[odijk-teunissen-2008]: appendix-e-bibliography.md#odijk-teunissen-2008
[odolinski-teunissen-2017]: appendix-e-bibliography.md#odolinski-teunissen-2017
[schaffrin-bock-1988]: appendix-e-bibliography.md#schaffrin-bock-1988
[singer-1970]: appendix-e-bibliography.md#singer-1970
[takasu-yasuda-2009]: appendix-e-bibliography.md#takasu-yasuda-2009
[teunissen-1995]: appendix-e-bibliography.md#teunissen-1995
[teunissen-2006]: appendix-e-bibliography.md#teunissen-2006
[teunissen-2010]: appendix-e-bibliography.md#teunissen-2010
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wu-1993]: appendix-e-bibliography.md#wu-1993
