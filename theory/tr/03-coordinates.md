# 3. Koordinatlar ve referans çerçeveleri

"Antenin konumu X = 4 075 580.242 m, Y = 931 854.128 m, Z = 4 801 568.326 m." Bu ne demektir, buradan enlem, boylam ve yüksekliği nasıl elde ederiz
ve bu konumu bir başkasıyla kuzey doğrultusunda nasıl karşılaştırırız? Peki aynı antenin iki doğru konumu neden birbirinden 90 cm farklı olur? İlk soru
geometriyle ilgilidir (3.1 ile 3.7 arasındaki kısımlar), ikincisi ise referans çerçeveleriyle (3.8 ile 3.12 arasındaki kısımlar). Bu bölüm için [ek A](appendix-a-mathematics.md)'dan
vektörler, dönme matrisleri ve kovaryansların yayılması, [2. bölümden](02-time.md) ise yalnızca ondalık yıl ve yıldız zamanı gerekir.

Bölüm boyunca örneğimiz, Almanya'da Bavyera Ormanı'ndaki Wettzell jeodezi gözlemevinde bulunan WTZR antenidir.

## 3.1 Dünya ile birlikte dönen koordinatlar

Bir noktayı üç sayıyla tanımlamak için bir başlangıç noktasına ve üç eksene ihtiyacımız vardır. Dünya üzerindeki noktalar için eksenlerin Dünya'ya bağlı olması kullanışlıdır; böylece bir evin
koordinatları bugün neyse yarın da odur. Uydularla konum belirlemede kullanılan sisteme **yer merkezli, yere sabit** (Earth-centred, Earth-fixed) sistem, kısaca ECEF denir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 2. bölüm):

* başlangıç noktası, okyanuslar ve atmosfer dahil bütün Dünya'nın kütle merkezidir; uydular bu nokta etrafında hareket eder;
* Z ekseni kuzey kutbunu gösterir;
* X ekseni ekvator düzlemindedir ve Greenwich meridyenini, yani sıfır boylamını gösterir;
* Y ekseni sistemi sağ el sistemine tamamlar: ekvatordadır ve 90 derece doğu boylamını gösterir.

Bu tür koordinatlara **kartezyen** koordinatlar denir. Önceki bölümlerdeki bütün hesaplar, en başta da uzaklıklar, bunlarla yapılır; çünkü Pisagor teoremi yeter. Ama bu koordinatlar bize
yukarının neresi olduğunu söylemez. WTZR için üç sayının üçü de milyonlarca metredir ve hiçbiri yükseklik değildir.

Bu eksenlerin uzayda döndüğünü unutmayın. Ekvatorda, ECEF'te "duran" bir nokta Dünya'nın ekseni etrafında 465 m/s ile hareket eder. Tek bir andaki uzaklıklar için bunun
önemi yoktur. Ama 0.07 s süren sinyal yolunda ve uyduların hareketinde önem kazanır; bununla [7. bölüm](07-orbits.md) ilgilenir.

## 3.2 Elipsoit

Dünya bir küre değildir. Döndüğü için kutuplarda basıktır: merkezden kutba uzaklık, merkezden ekvatora uzaklıktan 21 km daha kısadır.
Bunu anlatan en basit cisim dönel elipsoittir; bir elipsin kısa ekseni etrafında döndürülmesiyle oluşur. İki sayıyla verilir: (ekvatordaki) büyük yarı eksen $a$ ve
(kutuptaki) küçük yarı eksen $b$. $b$'nin yerine **basıklık** (flattening) kullanılır:

```math
f = \frac{a-b}{a} , \tag{3.1}
```

(Bu bölümde $f$ frekans değildir.) Aynı işi **dışmerkezliğin** (eccentricity) karesi de görür:

```math
e^2 = \frac{a^2 - b^2}{a^2} . \tag{3.2}
```

(3.1)'den gelen $b = a(1-f)$ ile $e^2 = 1 - (1-f)^2 = f(2-f)$ bağıntısını buluruz. GPS'te ve hemen hemen başka her yerde kullanılan WGS 84 elipsoidinin ([EPSG Geodetic Parameter Dataset][epsg]) değerleri şunlardır:

```math
a = 6\,378\,137\ \text{m}, \quad \frac1f = 298.257\,223\,563, \quad b = 6\,356\,752.314\ \text{m}, \quad e^2 = 0.006\,694\,380 .
```

Elipsoit matematiksel bir yüzeydir. Denizin gerçek yüzeyi ondan yaklaşık 100 m'ye varan miktarlarda sapar; bu konuya 3.6 kısmında döneceğiz.

## 3.3 Enlem, boylam ve yükseklik

### İki tür enlem

Boylam $\lambda_g$ kolaydır: ekvator düzleminde, X ekseni ile noktanın meridyeni arasındaki açıdır:

```math
\lambda_g = \mathrm{atan2}(Y, X) . \tag{3.3}
```

(atan2 fonksiyonu, $Y/X$ oranının ark tanjantıdır; iki sayının da işaretini kullanır ve böylece dört çeyrekten doğru olanı verir. $g$ indisi boylamı dalga boyundan ayırır.)

Enlem için iki seçenek vardır. Küre üzerinde, Dünya'nın merkezinde ekvator ile nokta arasındaki açıyı alırdık. Buna **yer merkezli enlem** (geocentric latitude) $\psi$ denir. Elipsoitte ise merkezden noktaya giden doğru yüzeye
dik değildir. Oysa orada duran bir insan için "yukarı", yaklaşık olarak dik doğrultudur. Bu yüzden haritaların ve alıcıların kullandığı alışılmış enlem,
$\varphi$ ile gösterilen **jeodezik enlemdir** (geodetic latitude): ekvator düzlemi ile elipsoidin noktadan geçen *normali* arasındaki açı. Normal, Dünya'nın merkezinden geçmez.

![Dünya'nın bir meridyen boyunca kesiti, yer merkezli enlem ve jeodezik enlem](figures/ch03-ellipsoid.svg)

*Dünya'nın P noktasının meridyeni boyunca kesiti. Basıklık yaklaşık yüz kat abartılmıştır. P'den geçen normal, elipsoidi Q'da, ekvator düzlemini
jeodezik enleme eşit bir açıyla, dönme eksenini de C noktasında keser. C ile Q arasındaki uzaklık, meridyene dik normal kesitin eğrilik yarıçapıdır.*

### Enlemden kartezyen koordinatlara

Meridyen düzleminde çalışıyoruz: dönme ekseninden uzaklık $p = \sqrt{X^2+Y^2}$ sağa, $Z$ yukarı doğrudur. Elips, şu denklemi sağlayan noktaların kümesidir:

```math
F(p, Z) = \frac{p^2}{a^2} + \frac{Z^2}{b^2} = 1 . \tag{3.4}
```

$F$'nin gradyanı, $F$'nin sabit olduğu çizgiye diktir. Demek ki normalin doğrultusu $(2p/a^2, 2Z/b^2)$'dir ve eğimi, tanım gereği, jeodezik enlemin tanjantıdır:

```math
\tan\varphi = \frac{Z/b^2}{p/a^2} = \frac{a^2}{b^2}\,\frac{Z}{p} = \frac{1}{1-e^2}\,\frac{Z}{p}
\quad\Rightarrow\quad Z = (1-e^2)\,p\,\tan\varphi . \tag{3.5}
```

Eksenlerin oranı için $b^2/a^2 = 1 - e^2$ eşitliğini kullandık; bu, (3.2)'nin başka bir yazılışıdır. $Z$'yi, $b^2 = a^2(1-e^2)$ ile birlikte (3.4)'e yerleştirip $p$ için çözüyoruz:

```math
\begin{aligned}
\frac{p^2}{a^2} + \frac{(1-e^2)^2 p^2\tan^2\varphi}{a^2(1-e^2)} &= 1\\
p^2\left[1 + (1-e^2)\tan^2\varphi\right] &= a^2 \\
p^2\left[\cos^2\varphi + (1-e^2)\sin^2\varphi\right] &= a^2\cos^2\varphi \\
p^2\left[1 - e^2\sin^2\varphi\right] &= a^2\cos^2\varphi .
\end{aligned}
```

Üçüncü satırda $\cos^2\varphi$ ile çarptık, dördüncüde $\cos^2\varphi + \sin^2\varphi = 1$ eşitliğini kullandık. Şu kısaltmayı yapalım:

```math
R_N = \frac{a}{\sqrt{1 - e^2\sin^2\varphi}} \tag{3.6}
```

O zaman elipsoit üzerindeki Q noktasının koordinatları $p = R_N\cos\varphi$ ve (3.5)'ten $Z = R_N(1-e^2)\sin\varphi$ olur.

$R_N$'ye **meridyene dik normal kesitin eğrilik yarıçapı** (radius of curvature in the prime vertical) denir. Çoğu kitapta sembolü $N$'dir; biz bu harfi ambiguity'lere ayırıyoruz. Anlamını şekil gösterir. Q'dan normal boyunca $R_N$ uzunluğunda çizilen bir doğru, eksene doğru $R_N\cos\varphi = p$ kadar ilerler. Demek ki
tam dönme ekseninin üzerinde, C'de biter. $R_N$, ekvatordaki $a$ değerinden kutuptaki $a^2/b$ = 6 399 594 m değerine kadar büyür.

Elipsoidin üstündeki bir P noktası, normal üzerinde **elipsoit yüksekliği** (ellipsoidal height) $h$ kadar daha dışarıdadır. Normalin birim vektörü $(\cos\varphi, \sin\varphi)$ olduğundan $p$'ye $h\cos\varphi$, $Z$'ye $h\sin\varphi$ ekleriz. Sonra boylamı kullanarak $p$'yi $X$ ve $Y$ bileşenlerine ayırırız:

```math
\begin{aligned}
X &= (R_N + h)\cos\varphi\cos\lambda_g\\
Y &= (R_N + h)\cos\varphi\sin\lambda_g\\
Z &= \left(R_N(1-e^2) + h\right)\sin\varphi .
\end{aligned} \tag{3.7}
```

**Örnek.** WTZR için $\varphi$ = 49.144 201 141°, $\lambda_g$ = 12.878 915 128°, $h$ = 666.0219 m. Bize $\sin\varphi = 0.756\thinspace 358\thinspace 348$ ve $\cos\varphi = 0.654\thinspace 157\thinspace 512$ gerekir. Buradan
$1 - e^2\sin^2\varphi = 0.996\thinspace 170\thinspace 293$ ve $R_N$ = 6 390 385.391 m bulunur. Eksenden uzaklık
$p = 6\thinspace 391\thinspace 051.413\cdot0.654\thinspace 157\thinspace 512$ = 4 180 754.289 m'dir. Koordinatlar da şöyle çıkar:

```math
\begin{aligned}
X &= 4\,180\,754.289\cdot\cos\lambda_g = 4\,075\,580.242\ \text{m},\\
Y &= 4\,180\,754.289\cdot\sin\lambda_g = 931\,854.128\ \text{m},\\
Z &= (6\,347\,605.722 + 666.022)\cdot0.756\,358\,348 = 4\,801\,568.326\ \text{m}.
\end{aligned}
```

### İki enlem birbirinden ne kadar farklıdır?

Elipsoit üzerindeki bir nokta için $\tan\psi = Z/p = (1-e^2)\tan\varphi$ olur. Fark ekvatorda ve kutuplarda sıfırdır; en büyük değerini 45 derece yakınında alır ve orada 11.5 yay dakikasına
ulaşır. Bu, yeryüzünde 21 km demektir. İki enlem birbirine karıştırılırsa konum bu uzaklığa kadar hatalı olur.

### Bir derece kaç kilometredir?

Bir enlemin basamaklarının ne anlama geldiğini bilmek işe yarar. $d\varphi$ kadar bir değişim noktayı meridyen boyunca $(R_M + h)d\varphi$ kadar kaydırır; burada $R_M$ meridyen elipsinin eğrilik yarıçapıdır. $d\lambda_g$ kadar bir
değişim ise noktayı paralel dairesi boyunca $(R_N + h)\cos\varphi d\lambda_g$ kadar kaydırır, çünkü bu dairenin yarıçapı $(R_N+h)\cos\varphi$'dir. $R_M$'yi bulmak için $p = R_N\cos\varphi$ ifadesinin $\varphi$'ye göre türevini alıyoruz. $W = 1 - e^2\sin^2\varphi$ ve $R_N = aW^{-1/2}$ ile türev şöyledir:

```math
\begin{aligned}
\frac{dp}{d\varphi} &= a\left[e^2\sin\varphi\cos\varphi\,W^{-3/2}\cos\varphi - W^{-1/2}\sin\varphi\right]\\
&= -a\,W^{-3/2}\sin\varphi\left[W - e^2\cos^2\varphi\right] = -\frac{a(1-e^2)}{W^{3/2}}\sin\varphi .
\end{aligned}
```

Kuzeye doğru $ds$ uzunluğunda bir adım $p$'yi $-\sin\varphi ds$ kadar değiştirir. Demek ki $\sin\varphi$'nin önündeki çarpan, radyan başına uzunluktur:

```math
R_M = \frac{a(1-e^2)}{(1 - e^2\sin^2\varphi)^{3/2}} . \tag{3.8}
```

WTZR'de $R_M$ = 6 372 009 m'dir. Bir derecelik enlem 111.2 km, bir derecelik boylam 73.0 km eder. Hızlı tahminler için:

| açı | kuzeye doğru | 49° enleminde doğuya doğru |
|---|---:|---:|
| 1° | 111 km | 73 km |
| 1′ | 1.85 km | 1.2 km |
| 1″ | 31 m | 20 m |
| 0.000 01° | 1.1 m | 0.7 m |
| 0.000 000 01° | 1.1 mm | 0.7 mm |

Derece cinsinden, beş ondalıklı koordinatlar bir metre için yeterlidir. Milimetre için dokuz ondalık gerekir.

## 3.4 Kartezyen koordinatlardan geri dönüş

Ters yön daha zordur: $X, Y, Z$ verilmiştir, $\varphi$ ve $h$ aranır. (3.7)'de bilinmeyen enlem hem $R_N$'nin içinde hem de sinüs ve kosinüste geçer; denklemler
ona göre basitçe çözülemez. Kapalı formüller ve çok iyi yaklaşıklıklar vardır, örneğin [Bowring (1976)][bowring-1976] formülü. Biz burada en basit yöntemi, **sabit nokta iterasyonunu** (fixed-point iteration) kullanıyoruz.

(3.7)'den $p = (R_N+h)\cos\varphi$ ve $Z = (R_N + h)\sin\varphi - e^2R_N\sin\varphi$ elde edilir. Son terimi sol tarafa geçirip ikinci denklemi birinciye bölüyoruz. $R_N + h$ çarpanı sadeleşir:

```math
\tan\varphi = \frac{Z + e^2 R_N\sin\varphi}{p} . \tag{3.9}
```

Aradığımız enlem iki tarafta da duruyor. Ama sağ tarafta küçük bir sayı olan $e^2$ ile çarpılıyor. Öyleyse yaklaşık bir enlem alın, sağ tarafı onunla hesaplayın; sol tarafta daha iyi bir enlem
elde edersiniz. Hiçbir şey değişmeyene kadar bunu tekrarlayın. İyi bir başlangıç, $h = 0$ olan bir nokta için geçerli değerdir, denklem (3.5): $\tan\varphi = Z/(p(1-e^2))$.

Bu ne kadar hızlı yakınsar? Sağ taraftaki enlem $\delta$ kadar hatalıysa, sol taraftaki, $\delta$ ile sağ tarafın türevinin çarpımı kadar hatalıdır. $\varphi_{\text{yeni}} = \arctan\left((Z + e^2R_N\sin\varphi)/p\right)$ ifadesinin türevini alıyor ve $R_N\sin\varphi$'nin $\varphi$'ye göre türevinin $R_N\cos\varphi/W$ olduğunu kullanıyoruz:

```math
\frac{d\varphi_{\text{yeni}}}{d\varphi} = \cos^2\varphi\cdot\frac{e^2}{p}\cdot\frac{R_N\cos\varphi}{W} = \frac{e^2\cos^2\varphi}{W}\cdot\frac{R_N}{R_N+h} . \tag{3.10}
```

Bu değer en çok 0.0067, WTZR'de 0.0029'dur. Her adım hatayı yaklaşık binde üç ile çarpar, yani her adım iki üç yeni basamak kazandırır. Enlem bilinince yükseklik $p = (R_N+h)\cos\varphi$ eşitliğinden bulunur:

```math
h = \frac{p}{\cos\varphi} - R_N . \tag{3.11}
```

Kutupların yakınında $\cos\varphi$ sıfıra gider ve (3.11) $0/0$ olur; orada bunun yerine (3.7)'nin üçüncü denklemi kullanılır: $h = Z/\sin\varphi - R_N(1-e^2)$.

```python
import numpy as np

A, F = 6378137.0, 1.0 / 298.257223563
E2 = F * (2.0 - F)

def prime_vertical(lat):                                         # equation (3.6)
    return A / np.sqrt(1.0 - E2 * np.sin(lat) ** 2)

def geodetic_to_ecef(lat, lon, h):                               # equation (3.7)
    rn = prime_vertical(lat)
    return np.array([(rn + h) * np.cos(lat) * np.cos(lon),
                     (rn + h) * np.cos(lat) * np.sin(lon),
                     (rn * (1.0 - E2) + h) * np.sin(lat)])

wtzr = np.array([4075580.2420, 931854.1279, 4801568.3264])
p = np.hypot(wtzr[0], wtzr[1])
lat = np.arctan2(wtzr[2], p * (1.0 - E2))                        # start: height zero
for step in range(5):
    rn = prime_vertical(lat)
    print(f"step {step}: latitude {np.degrees(lat):.11f} deg   height {p / np.cos(lat) - rn:10.5f} m")
    lat = np.arctan2(wtzr[2] + E2 * rn * np.sin(lat), p)         # equation (3.9)
lon, h = np.arctan2(wtzr[1], wtzr[0]), p / np.cos(lat) - prime_vertical(lat)
there_and_back = geodetic_to_ecef(lat, lon, h) - wtzr
print("back again, difference in mm:", np.abs(1e3 * there_and_back).max().round(5))
```

```text
step 0: latitude 49.14422105071 deg   height  668.58233 m
step 1: latitude 49.14420119774 deg   height  666.02921 m
step 2: latitude 49.14420114066 deg   height  666.02187 m
step 3: latitude 49.14420114049 deg   height  666.02185 m
step 4: latitude 49.14420114049 deg   height  666.02185 m
back again, difference in mm: 0.0
```

Daha başlangıç değeri enlemde 2.2 m'ye kadar doğrudur; yüksekliği ise 2.6 m hatalıdır. Üç adım sonra artık milimetrenin yüzde birinde bile bir şey değişmez.

## 3.5 Doğu, kuzey, yukarı

### Neden yerel bir sistem gerekir

Aynı antenin iki çözümü X, Y, Z'de $(-0.8, 0.3, 0.6)$ m farklıysa, fark yükseklikte midir, yatay konumda mı? Buna bakarak göremezsiniz. Bu yüzden GNSS'te kaliteyle ilgili bütün ifadeler
noktadaki bir **yerel sistemde** verilir: doğu, kuzey ve yukarı, kısaca ENU (east, north, up). Doğu ve kuzey, elipsoide teğet olan düzlemdedir; yukarı ise normaldir.

### Üç birim vektör

Bu doğrultuları (3.7)'den elde edebiliriz: koordinatlardan biri biraz büyüdüğünde nokta hangi yöne gider? Yükseklik büyüyünce nokta yukarı gider. (3.7)'nin $h$'ye göre türevi şudur:

```math
\mathbf e_U = \begin{pmatrix}\cos\varphi\cos\lambda_g\\ \cos\varphi\sin\lambda_g\\ \sin\varphi\end{pmatrix} . \tag{3.12}
```

Boylam büyüyünce nokta doğuya gider. $\lambda_g$'ye göre türev $(R_N+h)\cos\varphi\cdot(-\sin\lambda_g, \cos\lambda_g, 0)$'dır. Uzunluğu bir olan bir vektör istediğimiz için çarpanı atıyoruz:

```math
\mathbf e_E = \begin{pmatrix}-\sin\lambda_g\\ \cos\lambda_g\\ 0\end{pmatrix} . \tag{3.13}
```

Kuzey, ikisine de diktir. Sağ el sisteminde kuzey, $\mathbf e_N = \mathbf e_U\times\mathbf e_E$ vektörel çarpımıdır:

```math
\mathbf e_N = \begin{pmatrix}\cos\varphi\sin\lambda_g\cdot0 - \sin\varphi\cos\lambda_g\\ \sin\varphi\cdot(-\sin\lambda_g) - \cos\varphi\cos\lambda_g\cdot0\\ \cos\varphi\cos^2\lambda_g + \cos\varphi\sin^2\lambda_g\end{pmatrix}
= \begin{pmatrix}-\sin\varphi\cos\lambda_g\\ -\sin\varphi\sin\lambda_g\\ \cos\varphi\end{pmatrix} . \tag{3.14}
```

Bir fark vektörü $\Delta\mathbf r$'nin bir doğrultudaki bileşeni, o doğrultunun birim vektörüyle skaler çarpımıdır. Üç birim vektörü bir matrisin satırları olarak yazıyoruz; matris çarpımı üç skaler çarpımı birden yapar:

```math
\begin{pmatrix}\Delta e\\ \Delta n\\ \Delta u\end{pmatrix} = \mathbf R_{\text{ENU}}\,\Delta\mathbf r, \qquad
\mathbf R_{\text{ENU}} = \begin{pmatrix}
-\sin\lambda_g & \cos\lambda_g & 0\\
-\sin\varphi\cos\lambda_g & -\sin\varphi\sin\lambda_g & \cos\varphi\\
\cos\varphi\cos\lambda_g & \cos\varphi\sin\lambda_g & \sin\varphi
\end{pmatrix} . \tag{3.15}
```

![Solda: X, Y, Z eksenleriyle Dünya ve bir noktadaki yerel doğu, kuzey ve yukarı doğrultuları. Sağda: yerel sistemde bir uydunun azimutu ve yükseklik açısı](figures/ch03-enu.svg)

*Solda: Dünya üzerindeki bir noktada yerel sistem. Sağda: bir uyduya giden doğrultu. Azimut yatay düzlemde kuzeyden doğuya doğru, yükseklik açısı ise yatay düzlemden yukarı doğru sayılır.*

Satırlar birbirine diktir ve uzunlukları birdir; dolayısıyla $\mathbf R_{\text{ENU}}\mathbf R_{\text{ENU}}^\top = \mathbf I$ olur. Böyle bir matris bir dönmedir ve tersi, transpozesine eşittir. Geri dönüş yolu bu nedenle şöyledir:

```math
\Delta\mathbf r = \mathbf R_{\text{ENU}}^\top \begin{pmatrix}\Delta e\\ \Delta n\\ \Delta u\end{pmatrix} . \tag{3.16}
```

Aynı matris, tek tek eksenler etrafındaki dönmelerden de kurulabilir. $\mathbf R_1(\theta)$, $\mathbf R_2(\theta)$ ve $\mathbf R_3(\theta)$, *koordinat eksenlerini* birinci, ikinci ve üçüncü eksen etrafında $\theta$ açısı kadar döndürür (türetilişi [ek A](appendix-a-mathematics.md)'dadır):

```math
\begin{aligned}
\mathbf R_1(\theta) &= \begin{pmatrix}1&0&0\\0&\cos\theta&\sin\theta\\0&-\sin\theta&\cos\theta\end{pmatrix},\\[4pt]
\mathbf R_2(\theta) &= \begin{pmatrix}\cos\theta&0&-\sin\theta\\0&1&0\\\sin\theta&0&\cos\theta\end{pmatrix},\\[4pt]
\mathbf R_3(\theta) &= \begin{pmatrix}\cos\theta&\sin\theta&0\\-\sin\theta&\cos\theta&0\\0&0&1\end{pmatrix} .
\end{aligned} \tag{3.17}
```

Önce Z ekseni etrafında $90^\circ + \lambda_g$ kadar döndürün; artık X ekseni doğuyu gösterir. Sonra bu yeni eksen etrafında $90^\circ - \varphi$ kadar eğin; artık Z ekseni yukarıyı gösterir. Demek ki $\mathbf R_{\text{ENU}} = \mathbf R_1(90^\circ-\varphi)\mathbf R_3(90^\circ+\lambda_g)$. Alıştırma 3.4 sizden bu çarpımı açmanızı istiyor.

İki uyarı. Bu matris konumları değil *farkları* dönüştürür; bir noktanın X, Y, Z koordinatlarını onunla çarpmanın işe yarar bir anlamı yoktur. Ayrıca düzlem düzdür, Dünya ise değildir: elipsoit üzerinde $d$ uzaklığındaki bir nokta, yerel yatay düzlemin yaklaşık
$d^2/(2R)$ kadar altında kalır; bu, 1 km'de 8 cm, 10 km'de 7.8 m eder. Daha uzun bazlarda elipsoit yüksekliklerinin farkı, yukarı bileşeni değildir.

### Azimut ve yükseklik açısı

Bir uydu için $\Delta\mathbf r = \mathbf r^s - \mathbf r_r$, alıcıdan uyduya giden vektördür. Yerel bileşenlerinden, kuzeyden saat yönünde ölçülen azimut $\alpha$ ile yatay düzlemin üstündeki yükseklik açısı $E$'yi buluruz:

```math
\alpha = \mathrm{atan2}(\Delta e, \Delta n), \qquad E = \mathrm{atan2}\left(\Delta u, \sqrt{\Delta e^2 + \Delta n^2}\right) . \tag{3.18}
```

İlk formüldeki sıraya dikkat edin: önce doğu gelir, çünkü azimut kuzeyde sıfırdır ve doğuya doğru büyür. Ters yönde ise, yerel sistemde uyduya giden birim vektör şudur:

```math
\mathbf u_{\text{ENU}} = \begin{pmatrix}\sin\alpha\cos E\\ \cos\alpha\cos E\\ \sin E\end{pmatrix} . \tag{3.19}
```

**Örnek.** WTZR'den görülen, $(2170, 20\thinspace 590, 16\thinspace 640)$ km konumunda bir uydu. Fark vektörü $\Delta\mathbf r = (-1905.6, 19\thinspace 658.1, 11\thinspace 838.4)$ km'dir. $\sin\lambda_g = 0.2229$ ve $\cos\lambda_g = 0.9748$ ile doğu bileşeni şöyle bulunur:

```math
\Delta e = 0.2229\cdot1905.6 + 0.9748\cdot19\,658.1 = 19\,588\ \text{km},
```

Aynı yolla $\Delta n = 5835$ km ve $\Delta u = 10\thinspace 605$ km çıkar. Demek ki $\alpha = \mathrm{atan2}(19\thinspace 588, 5835) = 73.4^\circ$, yani doğunun biraz kuzeyi, ve
$E = \mathrm{atan2}(10\thinspace 605, 20\thinspace 439) = 27.4^\circ$.

```python
def enu_matrix(lat, lon):                                        # equation (3.15)
    sf, cf, sl, cl = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return np.array([[-sl, cl, 0.0], [-sf * cl, -sf * sl, cf], [cf * cl, cf * sl, sf]])

R_ENU = enu_matrix(lat, lon)
satellite = np.array([2170e3, 20590e3, 16640e3])
e, n, u = R_ENU @ (satellite - wtzr)
print(f"east {e / 1e3:.1f} km, north {n / 1e3:.1f} km, up {u / 1e3:.1f} km")
azimuth, elevation = np.degrees([np.arctan2(e, n), np.arctan2(u, np.hypot(e, n))])
print(f"azimuth {azimuth % 360:.3f} deg, elevation {elevation:.3f} deg")
```

```text
east 19588.3 km, north 5835.2 km, up 10605.2 km
azimuth 73.412 deg, elevation 27.423 deg
```

### Dönen Dünya ve duran gökyüzü

Bir uydunun hareket yasaları yalnızca dönmeyen eksenlerde basittir. Böyle bir sisteme **inersiyal** (inertial) sistem denir. Başlangıç noktası ve Z ekseni ECEF ile aynıdır, ama X ekseni gökyüzünde sabit bir
doğrultuyu, ilkbahar noktasını gösterir. ECEF eksenleri buna göre, ilkbahar noktası ile Greenwich arasındaki $\theta$ açısı kadar dönmüştür. Bu açıyı 2.5 kısmından tanıyoruz: yıldız zamanıdır. Demek ki dönüşüm, eksenlerin Z etrafında döndürülmesidir:

```math
\mathbf r_{\text{ECEF}} = \mathbf R_3(\theta)\,\mathbf r_{\text{inersiyal}} , \qquad \theta = \text{GMST}, \qquad \dot\theta = \omega_E .
```

Güneş'in ve Ay'ın doğrultuları için bu kadar doğruluk yeter. Santimetre düzeyindeki yörüngeler içinse Dünya'nın ekseninin durağan olmadığını da hesaba katmak gerekir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 2. bölüm). Eksen uzayda bir koni üzerinde hareket eder, bir turunu 26 000 yılda tamamlar ve buna küçük salınımlar eklenir
(presesyon ve nütasyon). Ayrıca yer kabuğu bu eksene göre hareket eder; bu yüzden kutup, çapı on metre kadar olan bir eğri üzerinde, bir yıllık ve yaklaşık 14 aylık periyotlarla dolaşır (**kutup hareketi**, polar motion). Analiz merkezleri yörüngelerini ECEF'e çevirirken bunların hepsini hesaba katar. Kullanıcıya tek bir dönme kalır: sinyalin
yolculuk süresi $\tau$ boyunca ECEF eksenleri $\omega_E\tau$ kadar, yani yaklaşık $5\times10^{-6}$ rad döner ([7. bölüm](07-orbits.md)).

## 3.6 Yükseklikler: elipsoitten mi, denizden mi?

GNSS, elipsoitten yükseklik $h$'yi verir. Harita ise deniz seviyesinden yükseklik $H$'yi gösterir. İkisi arasındaki fark 100 m'ye kadar çıkar; bunları karıştırmak uygulamada en sık yapılan hatalardan biridir.

Su yüksekten alçağa akar. Bu, geometriyle değil yerçekimiyle ilgili bir ifadedir. Denizin durgun haldeyken alacağı, karaların altında da devam ettirilen yüzeye **jeoit** denir. Jeoit her yerde çekül doğrultusuna diktir ve Dünya'nın
içindeki kütleler eşit dağılmadığı için tümsekleri ve çukurları vardır. Elipsoide göre, Hindistan'ın güneyindeki yaklaşık $-106$ m ile Yeni Gine yakınındaki yaklaşık $+85$ m arasında değişir ([Pavlis vd., 2012][pavlis-2012]). Jeoidin elipsoitten yüksekliğine **jeoit yüksekliği** (geoid height) $h_g$ dersek (çoğu yerde $N$ ile gösterilir), şu bağıntı geçerlidir:

```math
H = h - h_g . \tag{3.20}
```

Orta Avrupa'da $h_g$ kabaca 40 ile 50 m arasındadır. WTZR'nin elipsoit yüksekliği 666 m'dir; denizden yüksekliği bu miktar kadar daha azdır. İkinci bir sonuç da şudur: elipsoit yükseklikleri aynı olan iki nokta aynı seviyede olmak zorunda değildir; aralarındaki bir kanalda su akabilir.

**Jeoit modelleri.** Yükseklikleri dönüştürmek için bir $h_g$ tablosu gerekir. Bu tablo yerçekimi (gravite) ölçülerinden hesaplanır: uydular çekim alanının büyük tümseklerini hisseder, karadaki gravimetreler ve deniz yüzeyinin yüksekliği ise küçüklerini gösterir. Sonuç, küresel harmoniklerin toplamı ya da bir grid olarak yayımlanır. Global model EGM2008 ([Pavlis vd., 2012][pavlis-2012]) yaklaşık
10 km'ye kadar inen ayrıntıları gösterir. İyi gravite verisinin bulunduğu yerlerde nivelman yükseklikleriyle 5 ila 10 cm düzeyinde uyuşur; dağlarda ve verisi olmayan bölgelerde hatalar daha büyüktür. Ulusal modeller daha iyidir ve hiçbir gravite ölçüsünün veremeyeceği bir şeyi içerir: ulusal yükseklik sisteminin sıfırını. Bu sıfır vaktiyle bir limandaki ortalama su seviyesiyle tanımlanmıştır ve
global jeoitten birkaç desimetreye varan miktarlarda farklıdır. Resmi haritaya uyması gereken yükseklikler için o ülkenin modelini kullanın.

Grid noktalarının arasında enterpolasyon yapılır. EGM2008'in 5' aralıklı gridinde, çevredeki dört değerle (bilineer) yapılan enterpolasyonun hatası ortalama 12 mm, on altı değer ve kübik bir formülle ([Keys, 1981][keys-1981]) yapılanınki 4 mm'dir. İkisi de 500 000 noktada, doğrudan harmoniklerden hesaplanan değerlerle karşılaştırılarak ölçülmüştür.

```python
from pygnsslab.geoid import load_geoid

geoid = load_geoid("tests/data/egm2008_alps_sample.gtx")                # a small part of EGM2008
print(geoid)
lat, lon, h = 46.877100, 7.465277, 956.35                                # Zimmerwald, close to the station ZIMM
n = geoid.height(lat, lon)
print(f"geoid height {n:.2f} m, height above sea level {h - n:.2f} m")
```

```text
<Geoid egm2008_alps_sample: 46..48 deg north, 6..9 deg east, 5' x 5'>
geoid height 49.60 m, height above sea level 906.75 m
```

(`load_geoid("egm2008")` bütün Dünya'yı indirir.)

Aksi söylenmedikçe bu kitap yükseklik deyince elipsoit yüksekliğini anlar; pygnsslab da öyle.

Çekül doğrultusu da elipsoit normaliyle tam aynı değildir. Aralarındaki açıya çekül sapması (deflection of the vertical) denir; birkaç yay saniyesidir, dağlarda yaklaşık bir dakikaya kadar çıkar. GNSS'te "yukarı", elipsoidin
normalidir. Su terazisi ise çekül doğrultusunu gösterir.

## 3.7 Yerel sistemde belirsizlik

### Bir kovaryans matrisini döndürmek

Bir çözüm, üç koordinatın kovaryans matrisi $\mathbf Q_{XYZ}$ ile birlikte gelir ([4. bölüm](04-least-squares.md)). Yerel sistem için, ek A'da türetilen genel doğrusal fonksiyon kuralını kullanıyoruz: $\mathbf z = \mathbf B\mathbf x$ ise $\mathbf Q_z = \mathbf B\mathbf Q_x\mathbf B^\top$ olur. Buradan şunu elde ederiz:

```math
\mathbf Q_{\text{ENU}} = \mathbf R_{\text{ENU}}\,\mathbf Q_{XYZ}\,\mathbf R_{\text{ENU}}^\top . \tag{3.21}
```

Köşegen elemanlarının karekökleri doğu, kuzey ve yukarı standart sapmalarıdır. X, Y ve Z'nin üç standart sapmasını bir vektör gibi döndürmek yanlıştır. Köşegen dışındaki kovaryanslar da gerekir ve bunlar çoğunlukla büyüktür, çünkü
doğruluğu en düşük doğrultunun, yani yukarının, üç eksende de bileşeni vardır.

### Hata elipsi

İki standart sapma, yatay belirsizliği tam olarak anlatmaz. Başka bir doğrultuda, örneğin kuzeydoğuya doğru belirsizlik ne kadardır? Azimutu $\theta$ olan birim vektörün bileşenleri $\sin\theta$ (doğu) ve $\cos\theta$ (kuzey) olur. Konumun bu doğrultudaki varyansı, aynı kuralla şöyledir:

```math
\sigma^2(\theta) = \sigma_e^2\sin^2\theta + \sigma_n^2\cos^2\theta + 2\sigma_{en}\sin\theta\cos\theta ,
```

Burada $\sigma_{en}$, doğu ile kuzeyin kovaryansıdır. $\sin^2\theta = (1-\cos2\theta)/2$, $\cos^2\theta = (1+\cos2\theta)/2$ ve $2\sin\theta\cos\theta = \sin2\theta$ eşitlikleriyle ifade şu hale gelir:

```math
\sigma^2(\theta) = \frac{\sigma_n^2+\sigma_e^2}{2} + \frac{\sigma_n^2-\sigma_e^2}{2}\cos2\theta + \sigma_{en}\sin2\theta . \tag{3.22}
```

$A\cos x + B\sin x$ toplamı, genliği $\sqrt{A^2+B^2}$ olan ve en büyük değerini $x = \mathrm{atan2}(B, A)$'da alan tek bir dalgadır. Buna göre en büyük ve en küçük varyans ile en büyüğünün azimutu şöyledir:

```math
\sigma_{\max,\min}^2 = \frac{\sigma_n^2+\sigma_e^2}{2} \pm \sqrt{\left(\frac{\sigma_n^2-\sigma_e^2}{2}\right)^2 + \sigma_{en}^2}\,, \qquad
\theta_{\max} = \tfrac12\mathrm{atan2}\left(2\sigma_{en},\ \sigma_n^2-\sigma_e^2\right) . \tag{3.23}
```

Bunlar $2\times2$ kovaryans matrisinin özdeğerleridir; $\theta_{\max}$ ise büyük özdeğerin özvektörüne aittir. Bu doğrultularda $\sigma_{\max}$ ve $\sigma_{\min}$ yarı eksenlerine sahip elipse **standart hata elipsi** denir ([Ghilani, 2017][ghilani-2017], 19. bölüm).

Bu elipsin olasılığı nedir? İki eksen boyunca hataları kendi standart sapmaları cinsinden ölçün. O zaman elimizde, standart sapması 1 olan, birbirinden bağımsız ve normal dağılımlı iki sayı olur; elips de yarıçapı $k = 1$ olan bir daireye dönüşür. Merkezden
uzaklık $r$'nin olasılık yoğunluğu $r e^{-r^2/2}$'dir ($\tfrac{1}{2\pi}e^{-r^2/2}$ yoğunluğu ile $2\pi r$ çevresinin çarpımı). $k$ yarıçapının içinde kalma olasılığı şöyledir:

```math
P(k) = \int_0^k r\,e^{-r^2/2}\,dr = 1 - e^{-k^2/2} . \tag{3.24}
```

$k = 1$ için bu yalnızca %39.3'tür, tek boyuttaki %68 değil. %95 için $k = \sqrt{-2\ln 0.05} = 2.45$ gerekir. Üç boyutta standart elipsoidin içine yalnızca %19.9 düşer.

**Örnek.** WTZR'deki bir çözümün, milimetre kare cinsinden kovaryans matrisi şöyledir:

```math
\mathbf Q_{XYZ} = \begin{pmatrix}39&1&30\\1&8&7\\30&7&59\end{pmatrix} .
```

X, Y ve Z'nin standart sapmaları 6.2, 2.8 ve 7.7 mm'dir. Bu, yeryüzünde ne anlama gelir?

```python
Q_xyz = np.array([[39.0, 1.0, 30.0], [1.0, 8.0, 7.0], [30.0, 7.0, 59.0]])        # [mm^2]
Q_enu = R_ENU @ Q_xyz @ R_ENU.T
print("standard deviations east, north, up [mm]:", np.sqrt(np.diag(Q_enu)).round(2))
ve, vn, cov = Q_enu[0, 0], Q_enu[1, 1], Q_enu[0, 1]
mean, half = (vn + ve) / 2, np.hypot((vn - ve) / 2, cov)
major, minor = np.sqrt(mean + half), np.sqrt(mean - half)
azimuth = 0.5 * np.degrees(np.arctan2(2 * cov, vn - ve)) % 180
print(f"standard ellipse {major:.2f} x {minor:.2f} mm, azimuth {azimuth:.1f} deg")
print(f"95 % ellipse {2.4477 * major:.1f} x {2.4477 * minor:.1f} mm")

rng = np.random.default_rng(5)                                   # check by simulation
errors = rng.standard_normal((100_000, 2)) @ np.linalg.cholesky(Q_enu[:2, :2]).T
d2 = np.einsum("ij,jk,ik->i", errors, np.linalg.inv(Q_enu[:2, :2]), errors)
print(f"inside the standard ellipse: {100 * np.mean(d2 < 1):.1f} %")
print(f"inside the 95 % ellipse: {100 * np.mean(d2 < 2.4477 ** 2):.1f} %")
```

```text
standard deviations east, north, up [mm]: [3.02 4.05 8.97]
standard ellipse 4.31 x 2.64 mm, azimuth 25.4 deg
95 % ellipse 10.6 x 6.5 mm
inside the standard ellipse: 39.1 %
inside the 95 % ellipse: 95.0 %
```

En zayıf bileşen 9 mm ile yüksekliktir; kartezyen sayılara bakarak bunu göremezdik.

![Benzetimle üretilen yatay hatalar, standart elips ve yüzde 95 elipsi](figures/ch03-ellipse.svg)

*Simülasyon: örnekteki kovaryans matrisine sahip 700 rastgele hata, standart elips ve %95 elipsi.*

## 3.8 Referans çerçevesi nedir

### Eksenleri kimse görmedi

Buraya kadar ECEF'in başlangıç noktası ve eksenleri verilmiş gibi davrandık. Oysa Dünya'nın merkezinde bir işaret yoktur, kutup da her yıl metrelerce yer değiştirir. Alıcı eksenlerin
nerede olduğunu nereden bilir? Uyduların koordinatlarından. Uydularınki nereden bilinir? Yerdeki, koordinatları verilmiş istasyonlardan. Akıl yürütme bir döngüye girmiş gibi görünüyor; referans çerçeveleri tam burada devreye girer.

Sorunun temel bir nedeni vardır. GNSS uzaklık ölçer. Bütün istasyonları *ve* bütün uyduları birlikte bir metre kaydırırsak ya da birlikte döndürürsek hiçbir uzaklık değişmez. **Yalnızca uzaklık ölçülerinden
başlangıç noktası ve yönelim bulunamaz**; bunlar üzerinde anlaşmak gerekir. Buna datum problemi denir; [22. bölümde](22-network-adjustment.md) yeniden karşımıza çıkacak. (Başlangıç noktası için hareket yasaları yardım eder: uydu Dünya'nın kütle merkezinin etrafında döner, bu yüzden
uzun süre gözlenen yörüngesi bu noktanın nerede olduğunu gösterir. Yönelim ise anlaşma konusu olarak kalır.)

İki terimi birbirinden ayırmak gerekir.

* **Referans sistemi** (reference system), kâğıt üzerindeki tanımdır: başlangıç noktası Dünya'nın kütle merkezidir, ölçek SI metresinin ölçeğidir, yönelim daha eski bir sisteminkidir ve sistem, bir bütün olarak yer kabuğuna göre dönmemelidir ([Petit ve Luzum, 2010][petit-luzum-2010], 4. bölüm).
* **Referans çerçevesi** (reference frame) ise bu tanımın gerçekleştirilmesidir: gerçek noktaların ve onlara ait sayıların, yani belirli bir epoktaki koordinatlarının ve hızlarının listesidir. Bu noktalara göre ölçen herkes bu çerçevede çalışır.

Tanım hiç değişmez, ama daha çok ve daha iyi veri biriktikçe gerçekleştirme yenilenir. Uluslararası sistem ITRS'tir; gerçekleştirmeleri son verinin yılını taşır: ITRF97, ITRF2000, ..., ITRF2014, ITRF2020.

### ITRF nasıl oluşturulur

ITRF2020, dört uzay tekniğinin sonuçlarını birleştirir ([Altamimi vd., 2023a][altamimi-2023a]). Radyo teleskoplar uzak kuasarları gözler (VLBI), lazerler uydulara olan uzaklıkları ölçer (SLR),
uydu sistemleri GNSS ve DORIS ise sık bir ağ sağlar. Her birinin güçlü bir yanı vardır. Lazer uydularının yolunu, öteki uydularınkine göre daha katışıksız biçimde yerçekimi belirler; bu yüzden kütle merkezini, yani başlangıç noktasını SLR verir. Ölçeği SLR ve VLBI
belirler. GNSS ise istasyonları her yerde olduğu için hepsini birbirine bağlar. Aynı gözlemevindeki istasyonlar arasındaki bağlantı yerel ölçmelerle kurulur.

Sonuç, her istasyon için 2015.0 epokunda bir konum ve bir hızdır:

```math
\mathbf r(t) = \mathbf r(t_0) + \mathbf v\,(t-t_0) , \tag{3.25}
```

Yeni sürümlerde bunlara mevsimlik hareketler ve büyük depremlerden sonraki yavaş hareket de eklenmiştir.

### Kullanıcı çerçeveye nasıl girer

Uluslararası GNSS Servisi (IGS), ITRF'ten iyi GNSS istasyonlarını seçer ve onlar için kendi gerçekleştirmesini yayımlar ([Kouba, 2015][kouba-2015], 5.3.2 kısmı): IGS20, ITRF2020'ye karşılık gelir ve 27 Kasım 2022'den beri kullanılmaktadır; IGS14 ise ITRF2014'e karşılık geliyordu. IGb20 (Şubat 2025'ten beri) ve IGc20 (Kasım 2025'te duyuruldu) güncellemeleri tek tek istasyonların yeni koordinatlarını içerir, ama başlangıç noktası, ölçek ve yönelim değişmez ([IGS, 2024][igs-2024]; [IGS, 2025][igs-2025]). Bir IGS çerçevesi ile onun ITRF'i arasındaki farklar
istasyon belirsizlikleri düzeyindedir; ikisini eşit sayıyoruz. Analiz merkezleri yörüngeleri ve uydu saatlerini bu istasyonların koordinatlarıyla hesaplar.

* **Precise point positioning'de** (PPP) çerçeveyi kullanıcıya yörüngeler ve saatler taşır. Konum, ürünlerin çerçevesinde, örneğin IGS20'de ve **ölçülerin epokundadır**.
* **Bağıl konumlamada** çerçeveyi base istasyonu taşır. Rover, base koordinatlarının verildiği çerçeveyi ve epoku alır. Base koordinatları 10 cm hatalıysa, baz ne kadar iyi belirlenirse belirlensin, rover da 10 cm hatalıdır.
* **Tek noktadan konum belirlemede** (SPP) çerçeveyi navigasyon mesajındaki yörüngeler taşır. GPS için bu WGS 84'tür. Bugünkü gerçekleştirmeleri ITRF ile birkaç santimetre düzeyinde uyuşur ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 2. bölüm); bu, yöntemin doğruluğunun yanında çok küçüktür.

Demek ki birim sayıya nasıl aitse, epok da koordinatlara öyle aittir. "WTZR'nin $X$ değeri = 4 075 580.242 m" eksik bir ifadedir. "WTZR'nin IGS20'de, 2024.27 epokunda $X$ değeri = 4 075 580.242 m" ise tam bir ifadedir.

## 3.9 Bir çerçeveden ötekine

### Yedi parametre

İki çerçeve, aynı noktaların iki ayrı tanımıdır. Neler farklı olabilir? Başlangıç noktası (üç öteleme), eksenlerin yönelimi (üç dönme) ve metrenin uzunluğu (bir ölçek). Tam olarak bu farklara izin veren bir dönüşüm, şekillerin biçimini değiştirmez. Buna
**benzerlik dönüşümü** (similarity transformation) ya da Helmert dönüşümü denir ([Petit ve Luzum, 2010][petit-luzum-2010], 4. bölüm):

```math
\mathbf x_2 = \mathbf T + (1 + D)\,\mathbf R\,\mathbf x_1 . \tag{3.26}
```

$\mathbf T$ ötelemedir, $D$ çok küçük bir sayı olan ölçek farkıdır, $\mathbf R$ ise bir dönme matrisidir. Modern çerçeveler arasında bu sayılar çok küçüktür: $\mathbf T$ için milimetrelerle santimetreler arası, $D$ için milyarda birler (ppb), dönmeler için
yay saniyesinin binde birleri (miliyay saniyesi, mas). Bu birimlerin Dünya'nın yüzeyinde, merkezden 6371 km uzakta ne anlama geldiğini bilmekte yarar vardır:

```math
1\ \text{ppb} = 10^{-9}: \ 6.4\ \text{mm}, \qquad 1\ \text{mas} = 4.848\times10^{-9}\ \text{rad}: \ 31\ \text{mm} . \tag{3.27}
```

### Küçük açılar için dönme

*Noktaları* üç eksen etrafında $R_X$, $R_Y$, $R_Z$ küçük açıları kadar döndürüyoruz. Üçüncüsünü ele alalım. Düzlemde koordinatları $(x, y)$ olan bir nokta saat yönünün tersine $R_Z$ kadar döndürülünce koordinatları şöyle olur:

```math
x' = x\cos R_Z - y\sin R_Z, \qquad y' = x\sin R_Z + y\cos R_Z .
```

Radyan cinsinden küçük bir açı için $\cos R_Z \approx 1$ ve $\sin R_Z \approx R_Z$ yazılabilir. Bu yaklaşıklıkların hataları $R_Z^2/2$ ve $R_Z^3/6$'dır; 20 mas, yani $10^{-7}$ rad için bu $5\times10^{-15}$, Dünya'nın yüzeyinde ise 0.03 mikrometre eder. Buna göre:

```math
x' = x - R_Z\,y, \qquad y' = y + R_Z\,x .
```

Öteki iki eksen etrafındaki dönmelerde harfler çevrimsel olarak yer değiştirir, gerisi aynıdır: X etrafında $y' = y - R_Xz$ ve $z' = z + R_Xy$; Y etrafında $z' = z - R_Yx$ ve $x' = x + R_Yz$. Üçünü art arda uygularsak $R_XR_Y$ gibi çarpımlar ortaya çıkar; bunlar yine $10^{-14}$ mertebesindedir ve onları ihmal ediyoruz. O zaman
dönmelerin sırası önemini yitirir ve bütün değişimler toplanır:

```math
\mathbf R\,\mathbf x \approx \mathbf x + \begin{pmatrix}0&-R_Z&R_Y\\R_Z&0&-R_X\\-R_Y&R_X&0\end{pmatrix}\mathbf x = \mathbf x + \boldsymbol\rho_R\times\mathbf x, \qquad \boldsymbol\rho_R = \begin{pmatrix}R_X\\R_Y\\R_Z\end{pmatrix} . \tag{3.28}
```

Küçük bir dönme, dönme açılarının vektörüyle yapılan bir vektörel çarpımdır. Bunu (3.26)'ya yerleştiriyor, $D$ ile dönmenin çarpımını da ihmal ediyoruz:

```math
\boxed{\ \mathbf x_2 = \mathbf x_1 + \mathbf T + D\,\mathbf x_1 + \boldsymbol\rho_R\times\mathbf x_1\ } \tag{3.29}
```

### Tuzak: işaret için iki ayrı kural

Biz noktaları döndürdük, eksenleri yerinde bıraktık. Başka biri noktaları yerinde bırakıp eksenleri döndürebilir. Eksenleri pozitif bir açı kadar döndürmek, koordinatları, noktaları aynı büyüklükte negatif açı kadar döndürmekle aynı biçimde değiştirir. Her iki tanım da aynı semboller ve adlarla kullanılmaktadır ([EPSG Geodetic Parameter Dataset][epsg]):

* **konum vektörü kuralı** (position vector convention): noktalar döndürülür, matris (3.28)'deki gibidir. ITRF, bu kitap ve pygnsslab bunu kullanır.
* **koordinat çerçevesi kuralı** (coordinate frame convention): eksenler döndürülür, matristeki bütün işaretler terstir.

![Solda: nokta pozitif bir açı kadar döndürülür ve y koordinatı büyür. Sağda: eksenler aynı açı kadar döndürülür ve noktanın y koordinatı küçülür](figures/ch03-conventions.svg)

*Aynı açının iki anlamı. Solda: nokta döner, y koordinatı büyür. Sağda: eksenler döner, sabit noktanın yeni eksenlerdeki y koordinatı küçülür. Açı çok abartılmıştır.*

Burada yapılan bir hata, dönmeyi gidermek yerine iki katına çıkarır. Aşağıdaki Avrupa örneğimizde hata 1.75 m olurdu. Bir parametre takımının hangi kurala göre verildiğini nasıl anlarsınız?

1. Verilmişse matrise bakın. Birinci satır, ikinci sütunda $-R_Z$ varsa: konum vektörü kuralı.
2. Sayılarla çözülmüş bir örnek arayın ve onu hesaplayın.
3. Fiziksel düşünün. X ekseni üzerinde bir nokta alın. Konum vektörü kuralında pozitif bir $R_Z$ onu pozitif $y$ yönüne, doğuya kaydırır.
4. "Helmert dönüşümü" adına asla güvenmeyin. Bu ad işaret hakkında hiçbir şey söylemez.

### On dört parametre

Çerçeveler hareket eden istasyonlarla gerçekleştirilir; başlangıç noktaları, ölçekleri ve yönelimleri birbirine göre kayabilir. Bu yüzden yedi parametrenin her birine bir de değişim hızı verilir ([Altamimi ve Collilieux, 2024][altamimi-collilieux-2024]) ve $t_P$ referans epoku için geçerli on dört sayı elde edilir:

```math
P(t) = P(t_P) + \dot P\,(t - t_P) , \qquad P \in \{T_X, T_Y, T_Z, D, R_X, R_Y, R_Z\} . \tag{3.30}
```

**Yerine konacak epok, koordinatların epokudur**; bugünün tarihi de parametrelerin referans epoku da değildir.

Hızların da dönüştürülmesi gerekir. (3.29)'un zamana göre türevini alıyoruz. $\mathbf x_1$ ve parametreler $t$'ye bağlıdır:

```math
\mathbf v_2 = \mathbf v_1 + \dot{\mathbf T} + \dot D\,\mathbf x_1 + \dot{\boldsymbol\rho}_R\times\mathbf x_1 + \underbrace{D\,\mathbf v_1 + \boldsymbol\rho_R\times\mathbf v_1}_{\text{ihmal edilir}} . \tag{3.31}
```

Son terimler, yılda birkaç santimetrenin $10^{-7}$ katıdır.

Ters yöndeki dönüşümler ters dönüşümü kullanır. Parametreler küçük olduğundan bu, bütün işaretleri değiştirilmiş aynı formüle çok yakındır. Tam çözüm için (3.29) çözülür; bu, $D$ ve $\boldsymbol\rho_R$'den oluşan $\mathbf M$ matrisiyle $(\mathbf I + \mathbf M)\mathbf x_1 = \mathbf x_2 - \mathbf T$ doğrusal sistemidir.
Aralarında doğrudan parametre bulunmayan A ve B çerçeveleri arasındaki dönüşümler, ortak bir üçüncü çerçeve, çoğunlukla da en yeni ITRF üzerinden yapılır.

## 3.10 Levhalar hareket eder

Yer kabuğu, manto üzerinde yılda birkaç santimetre hareket eden birkaç büyük ve çok sayıda küçük levhadan oluşur ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 37. bölüm). Bu levhaların hiçbiriyle birlikte dönmeyen ITRF'te bu yüzden her istasyonun koordinatları değişir. WTZR her yıl 20 mm
doğuya, 15 mm kuzeye gider.

Küre üzerindeki rijit bir levha yalnızca tek bir biçimde hareket edebilir: Dünya'nın merkezinden geçen bir eksen etrafında döner. Bu, Euler'in bir teoremidir ve uzaklıkları koruyan, merkezi de sabit tutan bir hareketin dönme olmasından çıkar. Formülü zaten elimizde:
levha $\Delta t$ süresinde $\boldsymbol\omega\Delta t$ küçük açı vektörü kadar döner ve (3.28) denkleminden $\mathbf x(t+\Delta t) = \mathbf x + \boldsymbol\omega\Delta t\times\mathbf x$ çıkar. $\Delta t$'ye bölersek:

```math
\mathbf v = \boldsymbol\omega\times\mathbf x = \begin{pmatrix}\omega_Y Z - \omega_Z Y\\ \omega_Z X - \omega_X Z\\ \omega_X Y - \omega_Y X\end{pmatrix} . \tag{3.32}
```

(Burada $\boldsymbol\omega$ levhanın dönme vektörüdür, phase wind-up değil.) Koca bir kıtanın yatay hareketini üç sayı anlatır. Bu sayılar, levha sınırlarından uzaktaki istasyonların ölçülen hızlarından belirlenir. ITRF2020 için bu 13 levhada yapılmıştır ([Altamimi vd., 2023b][altamimi-2023b]).

**Örnek.** Avrasya levhası için $\boldsymbol\omega = (-0.085, -0.519, 0.753)$ mas/yıl'dır. Radyan cinsinden bu, yılda $(-4.121, -25.162, 36.506)\times10^{-10}$ eder. WTZR için:

```math
\begin{aligned}
v_X &= (-25.162\cdot4\,801\,568 - 36.506\cdot931\,854)\times10^{-10} = -15.5\ \text{mm/yıl}\\
v_Y &= (36.506\cdot4\,075\,580 + 4.121\cdot4\,801\,568)\times10^{-10} = \phantom{-}16.9\ \text{mm/yıl}\\
v_Z &= (-4.121\cdot931\,854 + 25.162\cdot4\,075\,580)\times10^{-10} = \phantom{-1}9.9\ \text{mm/yıl} .
\end{aligned}
```

(3.15) ile bu, 19.9 mm doğuya, 15.0 mm kuzeye ve 0.05 mm yukarıya karşılık gelir. Küre üzerinde bir dönme, noktayı yukarı taşıyamaz; geriye kalan küçük miktar basıklıktan gelir.

Modelin geçerliliği sınırlıdır. Kenarlarının yakınında levhalar rijit değildir. Örneğin Türkiye, Yunanistan ve İtalya'nın büyük bölümleri Avrasya'nın iç kesiminden farklı hareket eder ([McClusky vd., 2000][mcclusky-2000]; [Nocquet ve Calais, 2003][nocquet-calais-2003]). Düşey hareket ise modelde hiç yoktur. Hassas işlerde istasyonun kendi hızı kullanılır; bu hız bir koordinat
zaman serisinden elde edilir ([24. bölüm](24-time-series.md)). Altı Avrupa istasyonunda model, yayımlanmış yatay hızlarla yılda 1 mm düzeyinde uyuşur (pygnsslab ile ölçülmüştür, bkz. yazılımın dokümantasyonu).

## 3.11 Avrupa ile birlikte hareket eden bir çerçeve: ETRS89

Bütün evlerin koordinatlarının her yıl 2.5 cm değişmesi, tapu ve kadastro için büyük bir derttir. Bu yüzden Avrupa'nın kendi sistemi vardır: **ETRS89**. 1989.0 epokunda ITRS ile çakışacak, o andan sonra da Avrasya levhasının kararlı kısmıyla birlikte
hareket edecek biçimde tanımlanmıştır. Gerçekleştirmelerine ETRF denir, örneğin ETRF2000, ETRF2014 ve ETRF2020 ([Altamimi ve Collilieux, 2024][altamimi-collilieux-2024]). ETRS89'da Avrupa'nın iç kesimi durağandır. Avrupa'daki birçok ulusal koordinat sistemi buna dayanır. Öteki kıtalar da kendi levhaları için aynısını yapmıştır.

ITRF2020'den ETRF2020'ye dönüşüm, bu düşünceyi en yalın haliyle gösterir. 2015.0 referans epoku için verilen parametreleri, dönmeler dışında sıfırdır ([Altamimi ve Collilieux, 2024][altamimi-collilieux-2024]):

| | $R_X$ | $R_Y$ | $R_Z$ |
|---|---:|---:|---:|
| 2015.0'daki değer [mas] | 2.236 | 13.494 | $-19.578$ |
| değişim hızı [mas/yıl] | 0.086 | 0.519 | $-0.753$ |

Değişim hızlarını Avrasya levhasının dönmesiyle karşılaştırın: aynı sayılar, ters işaretle (0.001'lik fark yuvarlamadandır). Dönüşüm levhayı geri döndürür. Değerler de değişim hızlarının 26 yılla çarpımıdır, örneğin $0.519\cdot26 = 13.494$. 2015'ten 26 yıl öncesi 1989'dur.
1989.0 epokunda bütün dönmeler sıfırdır ve iki çerçeve, tam da tanımlandığı gibi, çakışır.

![WTZR'nin 1989 ile 2030 arasında ITRF2020 ve ETRF2020'deki yatay koordinatları](figures/ch03-drift.svg)

*Levha hareketi modeli ve tablodaki parametrelerle hesaplanmıştır: WTZR'nin 1989.0'a göre yatay koordinatları. İstasyon ITRF2020'de levhayla birlikte hareket eder, ETRF2020'de durağandır.*

Bu, bölümün başındaki soruyu da yanıtlar. PPP'den elde edilen IGS20'deki bir konum ile ETRS89'daki resmi konum farklıdır, çünkü levha 1989'dan beri yer değiştirmiştir: Nisan 2024'te WTZR'de bu fark, resmi konum ETRF2020'de ise 0.88 m, ETRF2000'de ise 0.92 m'dir. İki konum da doğrudur.

Daha eski olan ETRF2000'de, daha eski bir ITRF'e bağlı olduğu için, ayrıca ötelemeler ve bir ölçek vardır. Birçok ülke bunu benimsediğinden uygulamada önemlidir. ETRS89'un ulusal sürümleri ondan birkaç santimetre farklı olabilir; son adımı ulusal harita kurumu sağlar.

## 3.12 Eksiksiz bir örnek

### Başka çerçeve, aynı epok

WTZR'nin koordinatları 9 Nisan 2024'te IGS20'de belirlendi. Biz ETRF2000'de istiyoruz. ITRF2020'den ETRF2000'e dönüşümün 2015.0'daki parametreleri ve yıllık değişim hızları ([Altamimi ve Collilieux, 2024][altamimi-collilieux-2024]), koordinat dönüşümü parametrelerinin herkese açık bir derlemesi olan [EPSG Geodetic Parameter Dataset][epsg]'ten alınmıştır:

| | $T_X$ [mm] | $T_Y$ [mm] | $T_Z$ [mm] | $D$ [ppb] | $R_X$ [mas] | $R_Y$ [mas] | $R_Z$ [mas] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2015.0 | 53.8 | 51.8 | $-82.2$ | 2.25 | 2.106 | 12.740 | $-20.592$ |
| değişim hızı | 0.1 | 0.0 | $-1.7$ | 0.11 | 0.081 | 0.490 | $-0.792$ |
| 2024.2705 | 54.727 | 51.800 | $-97.960$ | 3.270 | 2.857 | 17.283 | $-27.934$ |

*1. adım, epok.* 9 Nisan, artık yılın 100. günüdür; demek ki $t = 2024 + 99/366 = 2024.2705$ ve $t - 2015.0 = 9.2705$ yıldır. Tablonun son satırı, ilk satır ile ikinci satırın 9.2705 katının toplamıdır.

*2. adım, ölçek.* $D\mathbf x$ = $3.270\times10^{-9}\cdot(4\thinspace 075\thinspace 580, 931\thinspace 854, 4\thinspace 801\thinspace 568)$ m = $(13.3, 3.0, 15.7)$ mm.

*3. adım, dönme.* Radyan cinsinden $\boldsymbol\rho_R = (1.3851, 8.3788, -13.5429)\times10^{-8}$ olur. $\mathbf x$ ile vektörel çarpımı şudur:

```math
\begin{aligned}
R_Y Z - R_Z Y &= (8.3788\cdot4\,801\,568 + 13.5429\cdot931\,854)\times10^{-8} = \phantom{-}528.5\ \text{mm}\\
R_Z X - R_X Z &= (-13.5429\cdot4\,075\,580 - 1.3851\cdot4\,801\,568)\times10^{-8} = -618.5\ \text{mm}\\
R_X Y - R_Y X &= (1.3851\cdot931\,854 - 8.3788\cdot4\,075\,580)\times10^{-8} = -328.6\ \text{mm} .
\end{aligned}
```

*4. adım, toplam*, ötelemeyle birlikte:

```math
\mathbf x_2 - \mathbf x_1 = \begin{pmatrix}54.7 + 13.3 + 528.5\\51.8+3.0-618.5\\-98.0+15.7-328.6\end{pmatrix} = \begin{pmatrix}\phantom{-}596.5\\-563.7\\-410.9\end{pmatrix}\ \text{mm} .
```

Bu vektörün uzunluğu 0.918 m'dir. Yerel sistemde 68 cm batıya, 61 cm güneye ve 1 cm aşağıya karşılık gelir. Bunun büyük kısmı, levhanın 1989'dan beri aldığı yolun tersidir: 70 cm batıya ve 53 cm güneye, yani ETRF2020'ye geçişteki kayma. Geri kalan 9 cm ötelemelerden, ölçekten ve ETRF2000'in biraz farklı dönmesinden gelir.

### Başka epok

Şimdi birinin, eski bir çözümle karşılaştırmak için koordinatları ITRF2014'te ve 2010.0 epokunda istediğini düşünelim. İki şeyin değişmesi gerekir: çerçeve ve zaman. **Çerçeveler arasındaki dönüşüm zamanı değiştirmez.** 2024.27'den 2010.0'a gitmek için istasyonun hızı gerekir, denklem (3.25). Güvenli
sıra şudur:

1. koordinatları *aynı* çerçevedeki bir hızla yeni epoka getirin: $\mathbf x(2010.0) = \mathbf x(2024.27) + \mathbf v(2010.0 - 2024.27)$;
2. *yeni* epokun, yani 2010.0'ın parametreleriyle öteki çerçeveye dönüştürün.

Ters sıra, yani önce 2024.27'de çerçeveyi, sonra zamanı değiştirmek, hız da (3.31) ile dönüştürülürse aynı sonucu verir. Böyle olması gerekir, çünkü (3.31), (3.29)'un türevidir.

```python
from pygnsslab import frames

MAS = np.pi / 180 / 3600e3
def helmert(x, t, value, rate):                                  # equations (3.29) and (3.30)
    """value: T [mm], D [ppb], R [mas] at 2015.0; rate: the same per year"""
    par = np.array(value) + np.array(rate) * (t - 2015.0)
    return x + 1e-3 * par[:3] + 1e-9 * par[3] * x + np.cross(par[4:] * MAS, x)

to_etrf2000 = ((53.8, 51.8, -82.2, 2.25, 2.106, 12.740, -20.592),
               (0.1, 0.0, -1.7, 0.11, 0.081, 0.490, -0.792))
to_itrf2014 = (-1.4, -0.9, 1.4, -0.42, 0, 0, 0), (0, -0.1, 0.2, 0, 0, 0, 0)
t = 2024 + 99 / 366

x_etrf = helmert(wtzr, t, *to_etrf2000)
print("ETRF2000 at 2024.27:", x_etrf.round(4))
print("  shift east, north, up [mm]:", (1e3 * R_ENU @ (x_etrf - wtzr)).round(1))
software = frames.transform(wtzr, "IGS20", "ETRF2000", "2024-04-09")[0]
print("  difference to pygnsslab [mm]:", np.abs(1e3 * (x_etrf - software)).max().round(4))

v = np.cross(np.array([-0.085, -0.519, 0.753]) * MAS, wtzr)      # Eurasian plate, (3.32)
print("velocity [mm/yr]:", (1e3 * v).round(2), "  east, north, up:", (1e3 * R_ENU @ v).round(2))
x_2014 = helmert(wtzr + v * (2010.0 - t), 2010.0, *to_itrf2014)
print("ITRF2014 at 2010.0: ", x_2014.round(4))
software = frames.transform(wtzr, "IGS20", "ITRF2014", "2024-04-09", plate="EURA",
                            target_epoch=2010.0)[0]
print("  difference to pygnsslab [mm]:", np.abs(1e3 * (x_2014 - software)).max().round(4))
```

```text
ETRF2000 at 2024.27: [4075580.8386  931853.5643 4801567.9156]
  shift east, north, up [mm]: [-682.4 -613.6  -12.5]
  difference to pygnsslab [mm]: 0.0
velocity [mm/yr]: [-15.48  16.86   9.87]   east, north, up: [19.88 15.03  0.05]
ITRF2014 at 2010.0:  [4075580.4598  931853.8865 4801568.1839]
  difference to pygnsslab [mm]: 0.0
```

ITRF2020 ile ITRF2014 bu yerde birbirinden yalnızca 4 mm farklıdır ([Altamimi vd., 2023a][altamimi-2023a]). Epoku unutmanın bedeli ise 14.27 yıl çarpı 25 mm, yani 36 cm olurdu.

## 3.13 Harita üzerinde koordinatlar

Haritacı ne X, Y, Z ister ne de açı; bir düzlemde metre cinsinden iki sayı ister: **sağa değer** (easting) $E$ ve **yukarı değer** (northing) $N$ (bu kısımda bu harfler yükseklik açısı ve ambiguity anlamına gelmez). Bir elipsoidin yüzeyi bozulmadan düzleme yayılamaz; bir portakal kabuğuyla deneyin. Ama neyin korunacağı seçilebilir. Haritacılıkta *açılar* korunur: küçük bir üçgenin biçimi aynı kalır, yalnızca
büyüklüğü değişir. Böyle bir haritaya **konform** (conformal) harita denir ([Snyder, 1987][snyder-1987]).

### İlk konform harita

Elipsoit üzerindeki küçük bir adımın uzunluğu $ds$ şu bağıntıyla verilir:

```math
ds^2=R_M^2\,d\varphi^2+R_N^2\cos^2\varphi\,d\lambda_g^2 , \tag{3.33}
```

Çarpan, meridyen doğrultusunda $R_M$, ona dik doğrultuda ise paralel dairesinin yarıçapı olan $R_N\cos\varphi$'dir. Enlem ve boylam doğrudan $x$ ve $y$ olarak çizilirse kareler dikdörtgene dönüşür, çünkü bu iki çarpan farklıdır. Bunu, enlemin yerine yeni bir $q$ değişkeni koyarak düzeltiyoruz; bu değişken, tam da iki çarpan eşit olacak biçimde büyür:

```math
dq=\frac{R_M}{R_N\cos\varphi}\,d\varphi\qquad\Rightarrow\qquad ds^2=R_N^2\cos^2\varphi\,(dq^2+d\lambda_g^2) . \tag{3.34}
```

Koordinatları $q$ ve $\lambda_g$ olan düzlemde küçük bir adım, gerçek uzunluğun her doğrultuda aynı katıdır. Bu konform bir haritadır; Mercator'un ünlü haritası. $R_M=a(1-e^2)/(1-e^2\sin^2\varphi)^{3/2}$ ve 3.3 kısmındaki $R_N$ ile integral çözülebilir (türev alarak sağlamasını yapın):

```math
q=\mathrm{artanh}(\sin\varphi)-e\,\mathrm{artanh}(e\sin\varphi) . \tag{3.35}
```

Bu haritanın ölçeği $1/(R_N\cos\varphi)$ enleme çok bağlıdır. Grönland Afrika kadar büyük görünür. Haritacılıkta bu işe yaramaz.

### Bütün ötekiler: karmaşık fonksiyonlar

Şimdi sıra, sanki haritalar için yaratılmış bir matematik parçasında. $q$ ve $\lambda_g$'yi tek bir karmaşık sayı $w=q+\mathrm i\lambda_g$ olarak alın ve türevlenebilir bir $F$ fonksiyonu uygulayın:

```math
z=x+\mathrm iy=F(q+\mathrm i\lambda_g) . \tag{3.36}
```

Küçük bir $dw$ adımı $dz=F'(w) dw$ olur. Bir karmaşık sayıyla çarpmak, büyüklüğü oranında uzatmak ve açısı kadar döndürmek demektir. Bunların ikisi de $dw$'nin bütün yönleri için aynıdır. Demek ki *hangi* fonksiyonu alırsak alalım, $F$ haritası yine konformdur ($F'$'nün sıfır olmadığı yerlerde). $F$'yi, bir çizgi üzerinde istediğimizi yapacak biçimde seçebiliriz.

Ne istiyoruz? Bir dilim, **orta meridyenin** (central meridian) birkaç derece doğusuna ve batısına uzanır. Bu meridyen üzerinde ($\lambda_g=0$, ondan başlayarak sayılır) uzunluklar gerçek olmalıdır: yukarı değer, ekvatordan meridyen boyunca ölçülen $G$ uzaklığıdır. Bu, $F$'yi gerçel değişkenler için belirler: $F(q)=G(\varphi(q))$. Böylece fonksiyon her yerde belirlenmiş olur, çünkü türevlenebilir bir karmaşık fonksiyonu bir çizgi
üzerindeki değerleri belirler. Sonuç **Transverse Mercator projeksiyonudur** (enine Mercator); Gauss ve Krüger'in adlarıyla da anılır.

### Nasıl hesaplanır

$G(\varphi(q))$ elemanter bir fonksiyon değildir. İki adımlı yolu [Krüger (1912)][kruger-1912] bulmuştur.

*1. adım: küre.* $q=\mathrm{artanh}(\sin\chi)$ ile bir $\chi$ enlemi tanımlayın; bu, (3.35) formülünün küre için ($e=0$) halidir. Bu **konform enlem** (conformal latitude) $\varphi$'den en çok 0.19° farklıdır. Yarıçapı 1 olan kürede meridyen uzunluğu doğrudan $\chi$'dir; demek ki $F$, $\chi(q)$ fonksiyonudur, $\sin\chi=\tanh q$, ama artık değişkeni karmaşıktır. Sonucu $\zeta'=\xi'+\mathrm i\eta'$ şöyle ayrılabilir:

```math
\xi'=\mathrm{atan2}(\tan\chi,\ \cos\lambda_g),\qquad \eta'=\mathrm{arsinh}\frac{\sin\lambda_g}{\sqrt{\tan^2\chi+\cos^2\lambda_g}} . \tag{3.37}
```

*2. adım: elipsoide dönüş.* Gerçek meridyen uzunluğu $\chi$ ile orantılı değildir, ama buna çok yakındır. $G=R_m\mu$ yazın; burada $R_m=6367.449$ km meridyenin ortalama yarıçapı, $\mu$ ise $\chi$ gibi 0 ile 90° arasında değişen **doğrultulmuş enlemdir** (rectifying latitude). $\mu-\chi$ farkı, ekvatorda ve kutupta sıfır olan ve Dünya'nın çevresi boyunca kendini tekrarlayan düzgün bir fonksiyondur. Demek ki bir Fourier sinüs serisidir:

```math
\mu=\chi+\sum_{j=1}^{\infty}\alpha_j\sin2j\chi\qquad\Rightarrow\qquad \xi+\mathrm i\eta=\zeta'+\sum_{j}\alpha_j\sin2j\zeta' . \tag{3.38}
```

Sağda $\chi$'nin yerini karmaşık sayı $\zeta'$ almıştır; hepsi bu. Katsayılar birinden ötekine 600 ila 1100 kat küçülür: $\alpha_1=8.4\times10^{-4}$, $\alpha_2=7.6\times10^{-7}$, $\alpha_3=1.2\times10^{-9}$. Krüger bunlar için formüller vermiştir; aşağıdaki program ise onları doğrudan tanımdan, Fourier serisine ait toplamlar olarak hesaplar. Sonunda koordinatlar şöyledir:

```math
E=E_0+k_0R_m\eta,\qquad N=N_0+k_0R_m\xi . \tag{3.39}
```

$k_0$ orta meridyendeki ölçektir, $E_0$ ve $N_0$ ise negatif sayıları önleyen sabitlerdir. Serinin daha çok terimi alınırsa hatalar, orta meridyenden 3900 km uzağa kadar yalnızca birkaç nanometredir ([Karney, 2011][karney-2011]).

### Dilimler

| | genişlik | $k_0$ | $E_0$ | $N_0$ |
|---|---:|---:|---:|---:|
| UTM (Universal Transverse Mercator), 1 ile 60 arası dilimler | 6° | 0.9996 | 500 km | 0, güneyde 10 000 km |
| 3 derecelik dilimler, örneğin Türkiye'de TM30 | 3° | 1 | 500 km | 0 |

$Z$ numaralı UTM diliminin orta meridyeni $6Z-183$ derecedir ([EPSG Geodetic Parameter Dataset][epsg]). Dilimi belirtilmemiş bir sağa değerin hiçbir değeri yoktur: $E=600$ km, $N=4500$ km noktası her dilimde vardır.

### Ölçek ve doğrultu

Ölçek faktörü, (3.34) ve (3.36)'dan $k=\lvert F'\rvert/(R_N\cos\varphi)$'dir. Kürede bu $k_0\cosh\eta'$ olur; orta meridyenden uzaklık $y=E-E_0$ alınırsa küçük $y$ değerleri için şu geçerlidir:

```math
k\approx k_0\left(1+\frac{y^2}{2R^2}\right) . \tag{3.40}
```

50, 100 ve 180 km'de bu, milyonda 31, 123 ve 400 eder. UTM'deki 0.9996 sayısının nedeni şimdi anlaşılıyor: ölçek ortada 400 ppm küçüktür, 180 km'de ise doğrudur; böylece hata 6°'lik dilimde yaklaşık %0.1'i aşmaz. 3 derecelik dilimlerde ve $k_0=1$ ile hata, 40° enleminde en çok 200 ppm kadardır.

Orta meridyen dışındaki meridyenler haritada eğri çizgilerdir. Gerçek kuzey ile yukarı değer ekseni arasındaki açıya **meridyen yakınsaması** (meridian convergence) $\gamma$ denir ([Karney, 2011][karney-2011]); bu, $F'$'nün açısıdır. Yaklaşık olarak:

```math
\gamma\approx\Delta\lambda_g\sin\varphi , \tag{3.41}
```

Kuzey yarımkürede orta meridyenin doğusunda pozitiftir. Elipsoit üzerindeki bir $\alpha$ azimutu, haritada $\alpha-\gamma$ açıklık açısı (grid bearing) olur.

![Solda: Transverse Mercator haritasında meridyenler ve paraleller; sağda: UTM ve ölçeği bir olan bir dilim için, orta meridyenden uzaklığa göre ölçek hatası](figures/ch03-mercator.svg)

*Solda: kuzey yarımkürenin geniş bir şeridi Transverse Mercator projeksiyonunda, çizgiler 10° aralıklı. Orta meridyen düzdür; ötekiler ona doğru bükülür. Sağda: bir çizginin haritada elipsoittekinden ne kadar uzun olduğu.*

**Haritadaki uzunluklar arazideki uzunluklar değildir.** 1000 m yükseklikteki iki nokta arasında tam 1 km olan bir baz, elipsoide indirgenince 157 mm kısalır (çarpan $R/(R+h)$); UTM'nin orta meridyeninde buna bir 400 mm daha eklenir. Uzunluğu UTM koordinatlarından alıp arazide şeritmetreyle ölçen bir inşaatçı yarım metre yanılır. Ya
$k R/(R+h)$ çarpanını ya da 3.5 kısmındaki yerel sistemi kullanın.

### Kendi projeksiyonumuz

```python
import numpy as np
from pygnsslab import projection

a, f = 6378137.0, 1 / 298.257223563
e = np.sqrt(f * (2 - f))

def iso(lat):
    """(3.35)"""
    return np.arctanh(np.sin(lat)) - e * np.arctanh(e * np.sin(lat))

# meridian distance by numerical integration, on a fine grid of latitudes
fine = np.linspace(0, np.pi / 2, 200001)
r_m = a * (1 - e ** 2) / (1 - e ** 2 * np.sin(fine) ** 2) ** 1.5
G = np.concatenate([[0], np.cumsum(0.5 * (r_m[1:] + r_m[:-1]) * np.diff(fine))])
radius = G[-1] / (np.pi / 2)
chi = np.arcsin(np.tanh(iso(fine[:-1])))                                 # without the pole, where q is infinite
chi, mu = np.append(chi, np.pi / 2), G / radius

# Fourier coefficients of mu - chi, with values at equally spaced chi
x = (np.arange(1000) + 0.5) / 1000 * np.pi / 2
d = np.interp(x, chi, mu - chi)
alpha = [2 * np.mean(d * np.sin(2 * j * x)) for j in (1, 2, 3)]
print(f"R_m = {radius:.3f} m, alpha =", " ".join(f"{v:.4e}" for v in alpha))

def transverse_mercator(lat, lon, lon0, k0, e0):
    chi_, dl = np.arcsin(np.tanh(iso(np.radians(lat)))), np.radians(lon - lon0)
    z = np.arctan2(np.tan(chi_), np.cos(dl)) + 1j * np.arcsinh(np.sin(dl) / np.hypot(np.tan(chi_), np.cos(dl)))
    z = z + sum(v * np.sin(2 * (j + 1) * z) for j, v in enumerate(alpha))
    return e0 + k0 * radius * z.imag, k0 * radius * z.real

lat, lon = 41.0151, 28.9795                                              # Istanbul
for name, lon0, k0 in (("utm35n", 27, 0.9996), ("tm30", 30, 1.0)):
    E, N = transverse_mercator(lat, lon, lon0, k0, 500000.0)
    p = projection.get_projection(name)
    E_, N_ = p.forward(lat, lon)
    gamma, k = p.factors(lat, lon)
    print(f"{p.name:12s}  E {E:.4f}  N {N:.4f} m   difference to pygnsslab {1e3 * np.hypot(E - E_, N - N_):.3f} mm")
    print(f"              scale {1e6 * (k - 1):+.1f} ppm, by (3.40) {1e6 * (k0 * (1 + (E - 5e5) ** 2 / 2 / 6.37e6 ** 2) - 1):+.1f};"
          f"   convergence {gamma:+.4f} deg, by (3.41) {(lon - lon0) * np.sin(np.radians(lat)):+.4f}")
```

```text
R_m = 6367449.146 m, alpha = 8.3773e-04 7.6085e-07 1.1976e-09
UTM zone 35N  E 666445.6391  N 4542320.6159 m   difference to pygnsslab 0.009 mm
              scale -59.0 ppm, by (3.40) -58.8;   convergence +1.2994 deg, by (3.41) +1.2991
TM30          E 414159.0025  N 4542751.9194 m   difference to pygnsslab 0.009 mm
              scale +90.7 ppm, by (3.40) +90.8;   convergence -0.6698 deg, by (3.41) -0.6697
```

Aynı noktanın iki dilimdeki sağa değerleri 250 km farklıdır ve bir kilometrelik bir çizgi, birinde ötekinden 150 mm daha uzundur. Yanlış olan bir şey yoktur; farklı olan, sayıların anlamıdır.

## 3.14 Sık yapılan hatalar

* **Epoku unutmak.** Epoku olmayan bir ITRF koordinatı eksiktir. On yıl sonra Avrupa'da 25 cm, Avustralya'da ya da Pasifik adalarında 70 cm bile hatalıdır.
* **Aynı hesapta çerçeveleri karıştırmak.** ETRS89'daki base istasyonu ile ikinci bir noktanın IGS20'deki PPP çözümü, 90 cm hatalı bir baz verir. Bağıl konumlamada yörüngeler ITRF'tedir; aslında base de öyle olmalıdır. Base konumundaki 1 m'lik bir hata, 10 km'lik bir bazı
  yaklaşık 1 m çarpı 10 km / 20 000 km, yani yarım milimetre değiştirir; çerçeveler arasındaki $1.6\times10^{-7}$ rad'lık dönme de bazı 1.6 mm döndürür. Demek ki baz *vektörü* neredeyse hiç etkilenmez, ama rover'ın konumu base'in çerçevesini devralır.
* **"Alıcım WGS 84'te çalışıyor, öyleyse koordinatlarım WGS 84."** Ekrandaki etiket pek bir şey söylemez. Önemli olan, çerçevenin kaynağıdır: yörüngeler ya da base istasyonu. WGS 84, GPS navigasyon mesajının çerçevesidir. ETRS89'da oldukları için ondan 90 cm'ye kadar farklı olan koordinatlara da çoğu zaman "WGS 84" etiketi yapıştırılır, çünkü elipsoitler hemen hemen aynıdır.
* **Elipsoit ile çerçeveyi karıştırmak.** Elipsoit, X, Y, Z'den enlem ve yükseklik hesaplamak için bir kuraldan ibarettir, denklem (3.7) ve (3.9). Elipsoidi değiştirmek bu sayıları değiştirir, ama noktayı yerinden oynatmaz.
* **Dönmelerin işaretini yanlış almak.** Bkz. 3.9 kısmı.
* **Elipsoit yüksekliğini deniz seviyesinden yükseklik sanmak.** 3.6 kısmı.
* **Harita koordinatlarından** ölçek faktörü ve yükseklik olmadan uzunluk hesaplamak ya da dilimi belirtilmemiş harita koordinatları kullanmak. 3.13 kısmı.
* **atan2'nin argümanlarının yerini değiştirmek.** Azimut atan2(doğu, kuzey)'dir; matematikteki açı ise atan2(kuzey, doğu) olurdu.

## Özet

* ECEF: başlangıç noktası kütle merkezinde, Z kutba, X Greenwich'e doğru; Dünya ile birlikte döner.
* Jeodezik enlem, elipsoit normalinin açısıdır. Denklem (3.7), $R_N = a/\sqrt{1-e^2\sin^2\varphi}$ ile enlem, boylam ve yükseklikten X, Y, Z'yi verir; geri dönüş yolu, her adımda ikiden fazla basamak kazandıran (3.9) iterasyonudur.
* Satırları doğu, kuzey ve yukarı olan $\mathbf R_{\text{ENU}}$ matrisi, denklem (3.15), farkları yerel sisteme döndürür; transpozesi geri döndürür. $\alpha = \mathrm{atan2}(\Delta e,\Delta n)$, $E = \mathrm{atan2}(\Delta u, \sqrt{\Delta e^2+\Delta n^2})$.
* Kovaryanslar $\mathbf R\mathbf Q\mathbf R^\top$ ile döndürülür. Standart hata elipsi %39'u, 2.45 kat büyük elips %95'i içerir.
* GNSS yükseklikleri elipsoit yükseklikleridir. Deniz seviyesinden yükseklik, bir jeoit modeliyle $H = h - h_g$'dir.
* Referans sistemi bir tanımdır; referans çerçevesi ise onun, belirli bir epoktaki koordinatları ve hızları bilinen noktalarla gerçekleştirilmesidir. GNSS sonuçları, yörüngelerin ya da base istasyonunun çerçevesindedir.
* $\mathbf x_2 = \mathbf x_1 + \mathbf T + D\mathbf x_1 + \boldsymbol\rho_R\times\mathbf x_1$, parametreler koordinatların epokunda alınır; dönmelerin işaret kuralını kontrol edin.
* Levhalar döner: $\mathbf v = \boldsymbol\omega\times\mathbf x$. ETRS89 Avrasya ile birlikte döner ve 1989'da ITRS ile çakışıyordu.
* Çerçeveyi değiştirmek epoku değiştirmez; bunun için bir hız gerekir.
* Transverse Mercator koordinatları açıları korur. Uzunluklar $k\approx k_0(1+y^2/2R^2)$ ile, doğrultular meridyen yakınsaması kadar değişir. UTM: $k_0=0.9996$, 6°'lik dilimler.

## Alıştırmalar

**3.1** Enlemi 0°, boylamı 90°, yüksekliği 100 m olan bir nokta ile yüksekliği 0 olan kuzey kutbu için X, Y ve Z'yi, olabildiğince hesap makinesi kullanmadan hesaplayın.

**3.2** Aynı antenin iki çözümü, 60° enleminde, enlemde 0.000 000 3° ve boylamda 0.000 000 3° farklıdır. Farklar milimetre cinsinden ne kadardır?

**3.3** Enlem biliniyorsa, bir noktanın yüksekliğinin $h$ önceden bilinmeden $h = p\cos\varphi + Z\sin\varphi - a\sqrt{1-e^2\sin^2\varphi}$ ifadesinden bulunduğunu gösterin. Bu formül ekvatorda ve kutuplarda neden iyidir?

**3.4** $\mathbf R_1(90^\circ-\varphi)\mathbf R_3(90^\circ+\lambda_g)$ çarpımını yapın ve sonucun (3.15) olduğunu gösterin.

**3.5** Avustralya'da $\varphi = -23.67^\circ$, $\lambda_g = 133.89^\circ$ konumundaki bir istasyon, $\boldsymbol\omega = (1.487, 1.175, 1.223)$ mas/yıl ile dönen Avustralya levhasıyla birlikte hareket ediyor. Hızını X, Y, Z'de ve doğu, kuzey, yukarı bileşenlerinde hesaplayın (6371 km'lik bir küre yeterlidir). İstasyon 2000'den beri ne kadar yer değiştirmiştir?

**3.6** Bir yatay konumun kovaryans matrisi $\sigma_e^2 = 25$, $\sigma_n^2 = 16$, $\sigma_{en} = 12$ mm²'dir. Standart elipsin eksenlerini ve azimutunu, ayrıca azimutu 135° olan doğrultudaki standart sapmayı hesaplayın. Sonuç geometri hakkında ne söylüyor?

**3.7** 3.12 kısmındaki iki sıranın, yani önce epok sonra çerçeve ile önce çerçeve sonra epokun aynı sonucu verdiğini kanıtlayın; (3.31) "ihmal edilebilir" terimleriyle birlikte kullanılsın, hız ve değişim hızları sabit olsun. Geriye hangi terim kalır?

**3.8** (Bilgisayar) Levhaların hızlarını bulun: `pygnsslab.frames.PLATES` içindeki her levha için, üzerindeki bir noktanın olabilecek en büyük hızını, $\lvert\boldsymbol\omega\rvert\cdot6371$ km, ve dönme kutbunun konumunu hesaplayın. En hızlı levha hangisidir?

**3.9** (Bilgisayar) WTZR'yi, dönmeleri yanlış kurala göre alarak dönüştürün. ETRF2000'deki hata ne kadar olur? Bu hata Dünya'nın neresinde en büyük olurdu?

**3.10** 5 km'lik bir yol, elipsoidin 800 m üstünde, UTM diliminin orta meridyeninden 90 km uzakta batıdan doğuya uzanıyor. Haritada ne kadar uzundur? Bu yükseklikte harita ile arazi, orta meridyenden hangi uzaklıkta uyuşurdu?

**3.11** (3.37)'nin orta meridyende ve ekvatorda ($q=0$) $\sin(\xi'+\mathrm i\eta')=\tanh(q+\mathrm i\lambda_g)$ eşitliğini sağladığını gösterin. Ekvatorda $\lambda_g=90^\circ$'de ne olur?

Çözümler [ek D](appendix-d-solutions.md)'dedir.

## Nerede kullanılıyor

* `pygnsslab.coords`: `geodetic_to_ecef` (3.7), sekiz iterasyonla `ecef_to_geodetic` (3.9), `enu_rotation` (3.15), `ecef_to_enu`, `enu_to_ecef`, `azimuth_elevation` (3.18), `rot1`, `rot2`, `rot3` (3.17).
* `pygnsslab.frames`: `transform`, ITRF2020, 2014, 2008, 2005, 2000, 97, 96, 94 ile ETRF2020, 2014, 2000 arasında, her zaman ITRF2020 üzerinden, (3.29) ile (3.31) arasını uygular; `plate_velocity` (3.32); sayılar `PARAMETERS` ve `PLATES` içindedir. IGS çerçeveleri kendi ITRF'lerine eşit sayılır ve (3.31)'in ihmal edilebilir terimleri atılır.
* `positioning.adjustment`: `ellipse`, 3.7 kısmındaki hata elipsini özdeğerlerden hesaplar. %95 için çarpan ancak varyans faktörü iyi biliniyorsa 2.45'tir; fazla ölçü sayısı azsa daha büyüktür ([22. bölüm](22-network-adjustment.md)). `PositionSolution.enu` çözümleri yerel sistemde verir.
* `pygnsslab.projection`: `TransverseMercator`, (3.37) ile (3.39) arasını sekiz katsayıyla hesaplar; katsayılar bizim programımızdaki gibi sayısal olarak bulunur. `utm`, `tm` ve `get_projection` dilimleri oluşturur, `factors` ölçeği ve yakınsamayı yaklaşıklık yapmadan verir.
* `pygnsslab.geoid`: `load_geoid`, `read_geoid` ve `Geoid.height`, 3.6 kısmı. Transverse Mercator dışındaki projeksiyonlar yazılımda yoktur.
* Komut satırında: çerçeveler ve epoklar için `pygnsslab transform`, koordinat türleri için `pygnsslab coords`, ayrıca konum hesaplayan bütün komutlarda `--map` ve `--geoid` seçenekleri. `--geoid` verilmedikçe yükseklikler elipsoit yüksekliğidir.

## Okuma önerileri

* [Altamimi vd. (2023a)][altamimi-2023a]: ITRF2020'nin nasıl oluşturulduğu.
* [Altamimi vd. (2023b)][altamimi-2023b]: levha hareketi modeli.
* [Altamimi ve Collilieux (2024)][altamimi-collilieux-2024]: ETRS89'un tanımı ve ITRF ile ETRF arasındaki parametreler.
* EPSG: koordinat dönüşümü parametrelerini içeren veri kümesi.
* Petit ve Luzum (ed.) (2010): yersel referans sisteminin kuralları.
* [Bowring (1976)][bowring-1976]: enlem için hızlı bir formül.
* [Karney (2011)][karney-2011] ve [Krüger (1912)][kruger-1912]: Transverse Mercator projeksiyonu.
* [Pavlis vd. (2012)][pavlis-2012]: jeoit modeli EGM2008.

[altamimi-2023a]: appendix-e-bibliography.md#altamimi-2023a
[altamimi-2023b]: appendix-e-bibliography.md#altamimi-2023b
[altamimi-collilieux-2024]: appendix-e-bibliography.md#altamimi-collilieux-2024
[bowring-1976]: appendix-e-bibliography.md#bowring-1976
[epsg]: appendix-e-bibliography.md#epsg
[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[igs-2024]: appendix-e-bibliography.md#igs-2024
[igs-2025]: appendix-e-bibliography.md#igs-2025
[karney-2011]: appendix-e-bibliography.md#karney-2011
[keys-1981]: appendix-e-bibliography.md#keys-1981
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kruger-1912]: appendix-e-bibliography.md#kruger-1912
[mcclusky-2000]: appendix-e-bibliography.md#mcclusky-2000
[nocquet-calais-2003]: appendix-e-bibliography.md#nocquet-calais-2003
[pavlis-2012]: appendix-e-bibliography.md#pavlis-2012
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[snyder-1987]: appendix-e-bibliography.md#snyder-1987
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
