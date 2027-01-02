# 12. Dünya katı değildir: gelgitler ve yükleme

Ayağımızın altındaki zemin günde iki kez birkaç desimetre yükselir ve alçalır. Çevremizdeki her şey onunla birlikte hareket ettiği için bunu kimse fark etmez. Uydu ise fark eder. Bu bölüm hareketin nereden geldiğini açıklar, Ay ve Güneş'in yol açtığı yer değiştirmeyi türetir, dönme ekseninin salınımından ve okyanusların ağırlığından doğan daha küçük hareketleri ele alır ve hangi hareketlerin koordinatlarda kaldığını söyler.

Bölüm, [3. bölümdeki](03-coordinates.md) koordinat sistemlerine ve gök cisimlerinin inersiyal ve Dünya'ya bağlı sistemlerdeki konumlarına ([7. bölüm](07-orbits.md)) dayanır.

## 12.1 Hareket eden bir noktanın koordinatları

Bir katalogdaki koordinatlar, yalnızca levhalarla birlikte yavaşça hareket eden bir noktaya aittir ([24. bölüm](24-time-series.md)). Zemindeki nokta işaretinin (marker) anlık konumu ise şöyledir:

```math
\mathbf r(t) = \mathbf r_0+\dot{\mathbf r}\,(t-t_0)+\Delta\mathbf r_{\text{tide}}(t)+\Delta\mathbf r_{\text{pole}}(t)+\Delta\mathbf r_{\text{okyanus}}(t)+\dots \tag{12.1}
```

$\Delta\mathbf r$ düzeltmeleri, bütün kullanıcıların üzerinde anlaştığı modellerle hesaplanır. Bu modeller **IERS Konvansiyonları**'nda yer alır ([Petit ve Luzum, 2010][petit-luzum-2010]). Değerlendirmede bilinmeyenler, nokta işaretinin $\mathbf r_0$ koordinatlarıdır. Her epokta, uyduya olan uzaklık hesaplanmadan önce düzeltmeler bu koordinatlara eklenir.

| neden | büyüklük | periyotlar |
|---|---|---|
| Ay ve Güneş katı Yer'in biçimini değiştirir | yükseklikte ekvatorda 55 cm'ye, Orta Avrupa'da 45 cm'ye kadar, yatayda 15 cm'ye kadar (tepeden tepeye) | yarım gün, bir gün, iki hafta, yarım yıl |
| kutup hareketi merkezkaç kuvvetini değiştirir | 2 cm'ye kadar | bir yıl, 14 ay |
| okyanus gelgitleri yer kabuğuna yük bindirir | kıyılarda birkaç cm'ye kadar, iç bölgelerde birkaç mm | birinci satırdaki gibi |
| atmosfer, su ve kar yer kabuğuna yük bindirir | birkaç mm'den 2 cm'ye kadar | günlerden bir yıla kadar, düzensiz |

## 12.2 Gelgit kuvveti

Dünya'yı ve Ay'ı ortak yörüngelerinde tutan, Ay'ın kütle çekimidir. Ay, Dünya'nın her parçasını aynı kuvvetle çekseydi hepsi aynı biçimde ivmelenirdi ve biz, serbest düşüşteki bir astronot gibi, hiçbir şey fark etmezdik. Oysa çekim uzaklıkla azalır. Ay'a bakan taraf merkezden daha kuvvetli, öbür taraf daha zayıf çekilir. **Gelgit kuvveti, bir noktadaki çekim ile Dünya'nın merkezindeki çekim arasındaki farktır.**

Dünya'nın merkezinden $d$ uzaklığında, kütlesi $M_b$ olan bir cisim alalım ve cismin altında, $r$ yarıçapında bulunan noktaya bakalım. İvmelerin farkı şudur:

```math
\Delta a = \frac{GM_b}{(d-r)^2}-\frac{GM_b}{d^2} \approx \frac{GM_b}{d^2}\left(1+\frac{2r}{d}\right)-\frac{GM_b}{d^2} = \frac{2GM_br}{d^3} ,
```

Bu ivme cisme doğru, yani yukarıya yönelmiştir. Karşı taraftaki nokta için $r$ yerine $-r$ yazılır. Sonuç $-2GM_br/d^3$ olur: cisimden *uzağa* yönelen bir kuvvet, ki bu da yine yukarı demektir. Demek ki biri cismin altında, biri karşı tarafta olmak üzere iki kabarıklık vardır. **Günde iki kez kabarma olmasının nedeni budur:** Dünya bu sürede kabarıklıkların altında bir kez döner.

![Gelgit ivmeleri](figures/ch12-forces.svg)

*Sağdaki bir cismin Dünya'nın yüzeyinde yol açtığı gelgit ivmesi (hesaplanmıştır; okların uzunluğu görelidir). Cisimle merkezi birleştiren doğru üzerindeki iki noktada ivme yukarıya, bunların ortasındaki çemberde ise yarı büyüklükte aşağıya yönelir.*

Ay için $\Delta a=1.1\times10^{-6}$ m/s² bulunur; bu, yerçekimi ivmesinin dokuz milyonda biridir. Güneş için bunun yarısıdır. Güneş, Dünya'yı Ay'dan neredeyse 200 kat daha kuvvetli çeker; ama gelgit kuvveti $1/d^3$ ile orantılıdır ve Güneş 390 kat daha uzaktadır.

## 12.3 Gelgit potansiyeli

Genel bir nokta için potansiyelle, yani gradyanı ivmeyi veren skaler bir fonksiyonla çalışmak daha kolaydır. Cismin $\mathbf r$ noktasındaki çekim potansiyeli $GM_b/\lVert\mathbf r_b-\mathbf r\rVert$ kadardır. Bundan merkezin sabit ivmesini, yani $GM_b \mathbf r_b/d^3$ ivmesini çıkarmamız gerekir; bu ivmenin potansiyeli $GM_b \mathbf r\cdot\mathbf r_b/d^3$ olur. Ayrıca potansiyel merkezde sıfır olsun diye bir sabit de çıkarılabilir:

```math
W = GM_b\left(\frac{1}{\lVert\mathbf r_b-\mathbf r\rVert}-\frac1d-\frac{\mathbf r\cdot\mathbf r_b}{d^3}\right) . \tag{12.2}
```

$\zeta$, Dünya'nın merkezinde nokta ile cisim arasındaki açı olsun; yani $\cos\zeta=\hat{\mathbf r}\cdot\hat{\mathbf r}_b$. Kosinüs teoremine göre $\lVert\mathbf r_b-\mathbf r\rVert=\sqrt{d^2-2dr\cos\zeta+r^2}$ olur. Bunun tersini, küçük bir oran olan $r/d$ (Ay için 1/60) cinsinden kuvvet serisine açıyoruz. $(1+\epsilon)^{-1/2}=1-\frac12\epsilon+\frac38\epsilon^2-\frac5{16}\epsilon^3+\dots$ açılımında $\epsilon=-2\frac rd\cos\zeta+\frac{r^2}{d^2}$ alıp terimleri kuvvetlerine göre sıralarsak şunu buluruz:

```math
\frac{1}{\lVert\mathbf r_b-\mathbf r\rVert} = \frac1d\left[1+\frac rd\cos\zeta+\frac{r^2}{d^2}\,\frac{3\cos^2\zeta-1}{2}+\frac{r^3}{d^3}\,\frac{5\cos^3\zeta-3\cos\zeta}{2}+\dots\right] . \tag{12.3}
```

Buradaki $\cos\zeta$ polinomları, $P_2$ ve $P_3$ **Legendre polinomlarıdır**. İlk iki terim, tam olarak (12.2) denkleminin çıkardığı terimlerdir. Geriye şu kalır:

```math
W = \frac{GM_b\,r^2}{d^3}P_2(\cos\zeta)+\frac{GM_b\,r^3}{d^4}P_3(\cos\zeta)+\dots \tag{12.4}
```

Gelgit 2. dereceyle başlar. $P_2(\cos\zeta)=\frac12(3\cos^2\zeta-1)$ fonksiyonu $\zeta=0$ ve $\zeta=180^\circ$ için 1, $\zeta=90^\circ$ için $-\frac12$ değerini alır: iki kabarıklık ve aralarındaki kuşak. 3. derece terimi bunun yalnızca $r/d$ katı, Ay için 1/60'ı kadardır.

**Su ne kadar yükselirdi?** Kuvvetleri anında izleyen bir okyanusun yüzeyi, toplam potansiyelin her yerde eşit olduğu bir yüzey olurdu. $\mathcal H$ kadar yükselmenin bedeli $g\mathcal H$ olduğuna göre $g \mathcal H=W$ yazılır. $g=GM_E/R^2$ ile **denge gelgitini** (equilibrium tide) buluruz:

```math
\mathcal H = \frac Wg = \underbrace{\frac{M_b}{M_E}\,R\left(\frac Rd\right)^3}_{\mathcal H_b}\,P_2(\cos\zeta) . \tag{12.5}
```

Sayılar şöyledir: $\mathcal H_{\text{Ay}}=0.36$ m, $\mathcal H_{\text{Güneş}}=0.16$ m.

## 12.4 Katı Yer nasıl karşılık verir

Dünya bir okyanus değildir, ama bütünüyle katı (rijit) de değildir. Gelgit kuvveti altında lastik bir top gibi elastik olarak biçim değiştirir. Gelgitlerin periyotları Dünya'nın serbest salınımlarınınkinden (bir saatin altında) çok daha uzun olduğundan, Dünya kuvveti neredeyse gecikmeden izler. Bu yüzden biçim değişimi potansiyelle orantılıdır. Orantı katsayıları, düşey yer değiştirme için **Love sayısı** $h$, yatay yer değiştirme için **Shida sayısı** $l$ ile gösterilir:

```math
u_r = h_2\,\frac{W_2}{g},\qquad \mathbf u_{\text{yatay}} = \frac{l_2}{g}\,\nabla_\zeta W_2 , \tag{12.6}
```

Burada $\nabla_\zeta$, birim küre boyunca alınan türevdir. Rijit bir cisim için $h_2=l_2=0$ olur. Denge gelgitini aynen izleyen bir yüzey için $h_2=1$ olur. (Dünya'nın tamamı akışkan olsaydı bu sayı daha da büyük olurdu, çünkü yer değiştiren kütleler birbirini çeker. Bunu (12.5) denkleminde göz ardı ettik.) Gerçek Dünya'nın sayıları, sismolojinin sağladığı iç yapı modellerinden elde edilir ve ölçülerle doğrulanır: $h_2\approx0.61$, $l_2\approx0.085$ ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm). Demek ki zemin, denge gelgitinin %60'ı kadar hareket eder.

Sonucu vektör olarak yazmak için $\cos\zeta=\hat{\mathbf r}\cdot\hat{\mathbf r}_b$ ifadesinin küre boyunca türevi gerekir. Nokta küçük bir yatay $\mathbf t$ vektörü kadar hareket ederse $\cos\zeta$ değeri $\mathbf t\cdot\hat{\mathbf r}_b$ kadar değişir. O halde gradyan, $\hat{\mathbf r}_b$ vektörünün yatay parçasıdır, yani $\hat{\mathbf r}_b-\cos\zeta \hat{\mathbf r}$ olur. $dP_2/d\cos\zeta=3\cos\zeta$ ile şu elde edilir:

```math
\Delta\mathbf r_{(2)} = \sum_{b}\mathcal H_b\left[h_2\,\frac{3\cos^2\zeta-1}{2}\,\hat{\mathbf r}+3\,l_2\cos\zeta\,\bigl(\hat{\mathbf r}_b-\cos\zeta\,\hat{\mathbf r}\bigr)\right] . \tag{12.7}
```

Toplam, Ay ve Güneş üzerinden alınır. IERS Konvansiyonları'nda bu formüle *1. adım* denir. Bize gereken tek şey, Ay ve Güneş'in Dünya'ya bağlı sistemdeki doğrultuları ve uzaklıklarıdır.

Bu formülün üç inceltmesi vardır.

**Enlem.** Dünya'nın basıklığı ve dönmesi nedeniyle bu sayılar az da olsa enleme bağlıdır ([Mathews vd., 1997][mathews-1997]):

```math
h_2 = 0.6078-0.0006\,P_2(\sin\varphi),\qquad l_2=0.0847+0.0002\,P_2(\sin\varphi) . \tag{12.8}
```

**3. derece.** (12.7) ile aynı yoldan, $dP_3/d\cos\zeta=\frac{15}{2}\cos^2\zeta-\frac32$, $h_3=0.292$, $l_3=0.015$ ve ek $R/d$ çarpanıyla şu bulunur:

```math
\Delta\mathbf r_{(3)} = \sum_b\mathcal H_b\,\frac Rd\left[h_3\,\frac{5\cos^3\zeta-3\cos\zeta}{2}\,\hat{\mathbf r}+l_3\left(\frac{15}{2}\cos^2\zeta-\frac32\right)\bigl(\hat{\mathbf r}_b-\cos\zeta\,\hat{\mathbf r}\bigr)\right] . \tag{12.9}
```

Bu terim Ay için yaklaşık 1.7 mm'ye ulaşır, Güneş için ihmal edilebilir.

**Rezonans (2. adım).** Dünya'nın, mantodan biraz farklı bir eksen çevresinde dönebilen sıvı bir çekirdeği vardır. Bu olası hareketin periyodu Dünya'ya bağlı sistemde yaklaşık bir gündür. Periyodu buna yakın olan gelgitler bu hareketi uyarır ve onlar için Love sayısı farklıdır ([Mathews vd., 1997][mathews-1997]): bunların en büyüğü olan $K_1$ harmonik bileşeninde (constituent) $h_2$ değeri 0.61 yerine 0.52'dir. Konvansiyonlar bunu her harmonik için ayrı ayrı, milimetre cinsinden dört sayıyla düzeltir ([Petit ve Luzum, 2010][petit-luzum-2010], tablo 7.3a): yükseklik için gelgitle aynı fazda olan $R_i$ ve faz dışı olan $R_o$, yatay bileşenler için de $T_i$ ve $T_o$. $\chi$, harmoniğin istasyonun bulunduğu yerdeki fazı olmak üzere günlük harmoniklerin düzeltmesi şöyledir:

```math
\begin{aligned}
\Delta u_r&=(R_i\sin\chi+R_o\cos\chi)\,\sin 2\varphi ,\\
\Delta u_n&=(T_i\sin\chi+T_o\cos\chi)\,\cos 2\varphi ,\\
\Delta u_e&=(T_i\cos\chi-T_o\sin\chi)\,\sin\varphi .
\end{aligned}
```

$K_1$ düzeltmesi açık farkla en büyüğüdür: $R_i=12.00$ mm. Fazı $\chi=\theta_G+\lambda_g+\pi$ olduğundan

```math
\Delta u_r = -0.0240\,\sin\varphi\cos\varphi\,\sin(\theta_G+\lambda_g)\ \text{m} \tag{12.10}
```

bulunur; $\theta_G$ Greenwich yıldız zamanıdır. En büyük değer 45° enleminde 12 mm'dir. (Daha eski metinlerde, örneğin [Kouba (2015)][kouba-2015], 0.025 yazar; çünkü onlar daha eski Love sayılarından yola çıkar.) Sırada, $K_1$ harmoniğinin Ay yörüngesinin dönen düğümünden kaynaklanan komşusu (1.73 mm) ve $P_1$ ($-1.23$ mm) vardır. Bu ikisi ve tablodaki öbür harmonikler alınmayıp yalnız $K_1$ alınırsa 45° enlemindeki yükseklik 1.7 mm (RMS), en çok 5 mm hatalı olur; bütün bir günün ortalamasında 0.1 mm'den azı kalır. Üç parça daha vardır ve bunlar 1 mm'nin altındadır: günlük ortalamada yok olmayan beş uzun periyotlu harmonik (tablo 7.3b), yatay hareketin enleme bağlılığı ve Dünya tam elastik olmadığı için küçük bir zaman gecikmesi. Rezonansı türetmiyoruz; sayılar konvansiyonlardan alınmıştır.

## 12.5 Bir günün gelgitini hesaplamak

Güneş'in ve Ay'ın konumları gerekir. Gelgitler için %1 doğruluk yeterlidir: 30 cm'nin %1'i 3 mm eder. Trigonometrik fonksiyonlardan oluşan kısa seriler bunu sağlar. Güneş bir elips üzerinde hareket eder ve boylamının en büyük terimi, bu hareket ile düzgün bir hareket arasındaki farktır. Ay ise Güneş'ten kuvvetli biçimde etkilenir ve daha çok terim ister ([Montenbruck ve Gill, 2000][montenbruck-gill-2000]). $l$, $l'$, $F$, $D$, Ay'ın hareketine ilişkin bütün kuramların temelindeki açılardır: Ay'ın ve Güneş'in ortalama anomalisi, Ay'ın düğüm noktasına olan açısal uzaklığı ve Güneş'e olan açısal uzaklığı.

```python
import numpy as np

AU, EARTH_RADIUS = 1.495978707e11, 6378136.6
MASS = {"sun": 332946.0482, "moon": 0.0123000371}                    # relative to the Earth

def sun_and_moon(days):
    """Earth-fixed positions [m] at days since 2000-01-01 12:00 (array of n), each (n, 3); sidereal time [rad]."""
    T, rad = days / 36525, np.pi / 180
    l, ls, F, D = ((a + b * T) * rad for a, b in ((134.963, 477198.868), (357.528, 35999.050), (93.272, 483202.018), (297.850, 445267.112)))
    # ecliptic longitude, latitude and distance
    lon_s = (280.460 + 36000.770 * T + 1.915 * np.sin(ls) + 0.020 * np.sin(2 * ls)) * rad
    r_s = AU * (1.00014 - 0.01671 * np.cos(ls) - 0.00014 * np.cos(2 * ls))
    lon_m = (218.32 + 481267.883 * T + 6.29 * np.sin(l) - 1.27 * np.sin(l - 2 * D) + 0.66 * np.sin(2 * D)
             + 0.21 * np.sin(2 * l) - 0.19 * np.sin(ls) - 0.11 * np.sin(2 * F)) * rad
    lat_m = (5.13 * np.sin(F) + 0.28 * np.sin(l + F) - 0.28 * np.sin(F - l) - 0.17 * np.sin(F - 2 * D)) * rad
    parallax = (0.9508 + 0.0518 * np.cos(l) + 0.0095 * np.cos(l - 2 * D) + 0.0078 * np.cos(2 * D) + 0.0028 * np.cos(2 * l)) * rad
    r_m = 6378137 / np.sin(parallax)
    eps = (23.4393 - 0.0130 * T) * rad                                # inclination of the ecliptic
    gmst = (280.46062 + 360.98564737 * days) * rad                    # angle between equinox and Greenwich
    out = []
    for lon, lat, r in ((lon_s, 0 * lon_s, r_s), (lon_m, lat_m, r_m)):
        x, y, z = r * np.cos(lat) * np.cos(lon), r * np.cos(lat) * np.sin(lon), r * np.sin(lat)
        y, z = np.cos(eps) * y - np.sin(eps) * z, np.sin(eps) * y + np.cos(eps) * z       # to the equator
        x, y = np.cos(gmst) * x + np.sin(gmst) * y, -np.sin(gmst) * x + np.cos(gmst) * y  # to the Earth-fixed frame
        out.append(np.stack([x, y, z], axis=1))
    return out[0], out[1], gmst

def solid_tide(xyz, days):
    """Displacement (n, 3) [m] of an Earth-fixed point: degree 2 and 3 and the K1 correction."""
    sun, moon, gmst = sun_and_moon(days)
    up = xyz / np.linalg.norm(xyz)
    p2 = 1.5 * up[2]**2 - 0.5
    h2, l2, h3, l3 = 0.6078 - 0.0006 * p2, 0.0847 + 0.0002 * p2, 0.292, 0.015
    total = np.zeros((days.size, 3))
    for position, mass in ((sun, MASS["sun"]), (moon, MASS["moon"])):
        d = np.linalg.norm(position, axis=1, keepdims=True)
        body = position / d
        c = (body @ up)[:, None]
        H = mass * EARTH_RADIUS * (EARTH_RADIUS / d)**3
        side = body - c * up
        total += H * (h2 * (3 * c**2 - 1) / 2 * up + 3 * l2 * c * side)
        total += H * EARTH_RADIUS / d * (h3 * (5 * c**3 - 3 * c) / 2 * up + l3 * (7.5 * c**2 - 1.5) * side)
    lon = np.arctan2(xyz[1], xyz[0])
    return total - 0.0240 * (up[2] * np.hypot(up[0], up[1]) * np.sin(gmst + lon))[:, None] * up

def local(lat, lon):
    """Rows: east, north, up."""
    return np.array([[-np.sin(lon), np.cos(lon), 0], [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                     [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]])

lat, lon = np.radians([46.9, 7.5])                                    # a place near Bern
frame = local(lat, lon)
station = 6371e3 * frame[2]
start = 8864.5                                                        # 2024-04-09 0 h: 8864.5 days after 2000-01-01 12 h
hours = np.arange(0, 24.01, 0.25)
enu = 1000 * solid_tide(station, start + hours / 24) @ frame.T
print("hour    east   north      up  [mm]")
for h in range(0, 25, 3):
    print("{:4d} {:7.1f} {:7.1f} {:7.1f}".format(h, *enu[4 * h]))
print(f"range of the height {np.ptp(enu[:, 2]):.0f} mm, mean of the day: north {enu[:-1, 1].mean():.0f} mm, up {enu[:-1, 2].mean():.0f} mm")
```

```text
hour    east   north      up  [mm]
   0    -7.2   -69.8    -6.9
   3   -36.0   -28.7  -113.6
   6    24.0     2.1  -156.4
   9    63.7   -36.9    33.8
  12    -0.5   -70.8   172.8
  15   -63.8   -34.8    24.7
  18   -26.3     2.9  -167.4
  21    28.5   -26.2  -136.6
  24     4.1   -61.8   -46.5
range of the height 355 mm, mean of the day: north -32 mm, up -46 mm
```

Yükseklik saatler içinde 36 cm değişir. Seçilen gün, yeni aydan bir gün sonradır (2024-04-08'de bir Güneş tutulması oldu); bu sırada Ay ve Güneş birlikte etki eder.

![İki hafta boyunca gelgit yer değiştirmesi](figures/ch12-day.svg)

*Katı Yer gelgitinin 46.9° K, 7.5° D noktasında yol açtığı yer değiştirme; örnekteki fonksiyonlarla hesaplanmıştır. Üstte: yeni aydan dolunaya 16 gün boyunca yükseklik. Altta: 2024-04-09 günü üç bileşen.*

Sonucu önce pygnsslab ile karşılaştırıyoruz; yazılım 12.4 kısmındaki bütün düzeltmeleri ve Güneş ile Ay için biraz daha doğru seriler kullanır. Ardından IERS'in kendi programıyla birlikte dağıttığı test örneğine bakıyoruz ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm). O program 2. adımın bütün düzeltmelerini içerir.

```python
from pygnsslab import gtime
from pygnsslab.models.tides import solid_earth_tide
from pygnsslab.orbits.sunmoon import sun_moon_ecef

worst = 0
for h, own in zip(hours, enu):
    t = np.datetime64("2024-04-09") + np.timedelta64(int(h * 3600), "s")
    s, m = sun_moon_ecef(t)
    worst = max(worst, np.abs(1000 * frame @ solid_earth_tide(station, s, m, t=t) - own).max())
print(f"largest difference to pygnsslab during the day: {worst:.1f} mm")

xyz = np.array([4075578.385, 931852.890, 4801570.154])                # IERS test: 2009-04-13 0 h UTC, given Sun and Moon
s = np.array([137859926952.015, 54228127881.435, 23509422341.696])
m = np.array([-179996231.920, -312468450.132, -169288918.592])
result = solid_earth_tide(xyz, s, m, t=np.datetime64("2009-04-13T00:00:15"))                # GPS time was 15 s ahead of UTC
print("pygnsslab", np.round(1000 * result, 2), "mm; IERS programme [77.00 63.04 55.17] mm")
```

```text
largest difference to pygnsslab during the day: 1.6 mm
pygnsslab [77.02 63.04 55.19] mm; IERS programme [77.00 63.04 55.17] mm
```

Kısa fonksiyonumuzun dışarıda bıraktığı terimler, Güneş ve Ay için kullandığı daha basit serilerle birlikte, bu günde en çok 1.6 mm eder. pygnsslab ise IERS'in programıyla 0.03 mm düzeyinde uyuşur.

## 12.6 Periyotlar nereden gelir

Dünya döndükçe $\zeta$ açısı değişir. $\delta$, cismin deklinasyonu (gökyüzündeki enlemi), $H$ de saat açısı (cisim ile istasyon arasındaki boylam farkı) olsun. O zaman $\cos\zeta=\sin\varphi\sin\delta+\cos\varphi\cos\delta\cos H$ olur. Bunu $P_2$ içinde yerine koyuyor ve $\cos^2H=\frac12(1+\cos2H)$ eşitliğini kullanıyoruz:

```math
P_2(\cos\zeta) = \underbrace{P_2(\sin\varphi)\,P_2(\sin\delta)}_{\text{uzun dönemli}}+\underbrace{\tfrac34\sin2\varphi\,\sin2\delta\,\cos H}_{\text{günde bir}}+\underbrace{\tfrac34\cos^2\varphi\,\cos^2\delta\,\cos2H}_{\text{günde iki}} . \tag{12.11}
```

Bu ayrıştırma, gelgitin her yerdeki davranışını açıklar.

* **Günde iki kez**: en büyük parça; ekvatorda en kuvvetli, kutuplarda sıfırdır.
* **Günde bir kez**: 45° enleminde en kuvvetlidir ve yalnızca cisim ekvatorun üzerinde değilse ortaya çıkar. Bir gündeki iki kabarmanın eşit olmamasına yol açar.
* **Uzun periyotlar**: Dünya'nın dönmesine bağlı değildir. Cismin deklinasyonuyla değişir; periyodu Ay için iki hafta, Güneş için yarım yıldır. Kutuplarda en kuvvetlidir.

![Gelgitin üç grubunun enleme göre değişimi](figures/ch12-latitude.svg)

*Ay ve Güneş'in birlikte en büyük etkisi için (12.11) denklemindeki üç grubun düşey genlikleri. Yeşil bant, deklinasyon 0° ile 23.4° arasında değişirken yavaş parçanın içinde hareket ettiği aralıktır.*

Yeni ayda ve dolunayda Güneş ve Ay aynı yönde etki eder, 0.36 + 0.16 m (**büyük gelgit**, spring tide). Yarım ayda birbirlerine karşı etki ederler, 0.36 − 0.16 m (**küçük gelgit**, neap tide).

Cisimlerin deklinasyonu, uzaklığı ve birbirine göre konumu karmaşık biçimde değişir, ama bütün değişimler periyodiktir. Bu yüzden gelgit, çok sayıda saf salınımın, yani **harmonik bileşenlerin** (constituents) toplamı olarak yazılabilir. Bunların gelenekselleşmiş adları vardır. $M_2$, ekvator düzleminde düzgün hareket eden bir Ay'ın yarım günlük gelgitidir. $S_2$, Güneş'inkidir. $K_1$, $O_1$ ve $P_1$ birlikte günlük parçayı anlatır. Bunlara 12.9 kısmında okyanus yüklemesi için ihtiyacımız olacak.

## 12.7 Ortalama sıfır değildir

(12.11) denklemindeki uzun periyotlu parçanın ortalaması sıfır değildir. Saat açısı düşer ve $\langle P_2(\sin\delta)\rangle=\frac32\langle\sin^2\delta\rangle-\frac12$ kalır. Güneş, ekvatora göre $\varepsilon=23.44^\circ$ eğik bir çember üzerinde hareket eder; bu yüzden $\sin\delta=\sin\varepsilon\sin\lambda_\odot$ ve $\langle\sin^2\delta\rangle=\frac12\sin^2\varepsilon=0.079$ olur. Ay'ın ortalaması da neredeyse aynıdır. Buradan $\langle P_2(\sin\delta)\rangle=-0.381$ çıkar ve yükseklikteki ortalama yer değiştirme şöyle olur:

```math
\bar u_r = 0.6078\times(0.36+0.16)\times(-0.381)\,P_2(\sin\varphi)\approx-0.12\,P_2(\sin\varphi)\ \text{m} . \tag{12.12}
```

Sözle anlatırsak: Ay ve Güneş hep ekvator düzleminin yakınındadır ve bu yüzden Dünya'yı sürekli olarak biraz daha basık bir biçime çeker. Buna **kalıcı gelgit** (permanent tide) denir. Konvansiyonlar şu değerleri verir ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm):

```math
\bar u_r = \bigl[-0.1206+0.0001\,P_2(\sin\varphi)\bigr]P_2(\sin\varphi),\qquad
\bar u_{\text{kuzey}} = \bigl[-0.0252-0.0001\,P_2(\sin\varphi)\bigr]\sin2\varphi \quad[\text m] . \tag{12.13}
```

Kutuplar, Ay ve Güneş'in olmadığı duruma göre 12 cm daha alçakta, ekvator ise 6 cm daha yüksektedir.

Bu sabit parça koordinatların içinde mi olmalı, düzeltmenin içinde mi? İkisi de olabilir ve ikisi de kullanılır.

* **Gelgitsiz (tide-free) koordinatlar:** (12.7) yer değiştirmesinin tamamı, ortalamasıyla birlikte, düzeltmedir. Koordinatlar Ay'ın ve Güneş'in olmadığı, kimsenin gözleyemeyeceği bir Dünya'yı anlatır. Uluslararası referans çerçevesi ITRF ve IGS'in bütün ürünleri tarihsel nedenlerle bu tanımı kullanır ([Petit ve Luzum, 2010][petit-luzum-2010]). (Tam adı "conventional tide free", yani konvansiyonel gelgitsizdir; çünkü Dünya kalıcı bir kuvvete, periyodik bir kuvvete verdiğinden farklı Love sayılarıyla karşılık verirdi.)
* **Ortalama gelgitli (mean-tide) koordinatlar:** yalnız değişen parça düzeltmedir. Koordinatlar noktanın ortalama konumunu anlatır.

47° enleminde iki yükseklik arasında 36 mm fark vardır. Farklı kaynaklardan gelen koordinatları veya yükseklikleri karşılaştıran biri, bunların hangi tanımı kullandığını bilmek zorundadır.

```python
def yearly_mean(latitude, years=18.6):
    fr = local(np.radians(latitude), 0.0)
    days = 8400 + np.arange(0, years * 365.25, 0.31)                   # the step avoids any resonance with the day
    return 1000 * (solid_tide(6371e3 * fr[2], days) @ fr.T).mean(axis=0)

for latitude in (0, 46.9, 90):
    p2 = 1.5 * np.sin(np.radians(latitude))**2 - 0.5
    mean = yearly_mean(latitude)
    print(f"latitude {latitude:4.1f}: mean of 18.6 years north {mean[1]:6.1f}, up {mean[2]:7.1f} mm; formula north "
          f"{1000 * (-0.0252 - 0.0001 * p2) * np.sin(2 * np.radians(latitude)):6.1f}, up {1000 * (-0.1206 + 0.0001 * p2) * p2:7.1f} mm")
```

```text
latitude  0.0: mean of 18.6 years north   -0.0, up    60.3 mm; formula north   -0.0, up    60.3 mm
latitude 46.9: mean of 18.6 years north  -25.2, up   -36.1 mm; formula north  -25.2, up   -36.1 mm
latitude 90.0: mean of 18.6 years north    0.0, up  -120.5 mm; formula north   -0.0, up  -120.5 mm
```

18.6 yıl, Ay'ın yörünge düzleminin bir tam tur döndüğü süredir.

## 12.8 Kutup gelgiti

Dönme ekseni Dünya'nın içinde sabit değildir. Yavaşça sürüklenen bir ortalama konumun çevresinde, çapı on metre kadar olan bir çember içinde gezinir ([3. bölüm](03-coordinates.md)). Eksenle birlikte merkezkaç kuvveti de değişir ve Dünya biçim değiştirir.

Dönme vektörü $\boldsymbol\Omega$ için merkezkaç kuvvetinin potansiyeli $V=\frac12\lVert\boldsymbol\Omega\times\mathbf r\rVert^2=\frac12\bigl(\Omega^2r^2-(\boldsymbol\Omega\cdot\mathbf r)^2\bigr)$ olur. Kutup, Greenwich'e doğru küçük bir $m_1$ açısı ve 90° doğuya doğru küçük bir $m_2$ açısı kadar kaymışsa $\boldsymbol\Omega=\Omega (m_1,m_2,1)$ yazılır. Kutup uzaklığı (colatitude) $\theta=90^\circ-\varphi$, boylamı $\lambda_g$ olan bir nokta $\mathbf r=r(\sin\theta\cos\lambda_g,\sin\theta\sin\lambda_g,\cos\theta)$ konumundadır. Buna göre:

```math
(\boldsymbol\Omega\cdot\mathbf r)^2 = \Omega^2r^2\bigl(\cos\theta+\sin\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\bigr)^2
\approx\Omega^2r^2\bigl(\cos^2\theta+\sin2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\bigr) .
```

Potansiyeldeki değişim, ikinci terimin yarısının eksi işaretlisidir:

```math
\Delta V = -\frac{\Omega^2r^2}{2}\sin2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g) . \tag{12.14}
```

Bu, 2. dereceden bir fonksiyondur ve Dünya önceki gibi karşılık verir: $u_r=h_2\Delta V/g$ olur; yatay bileşenler de türevlerin $l_2/g$ katıdır. Çarpan $\Omega^2r^2/(2g)\approx11.0\times10^3$ m'dir. $m_1$ ve $m_2$ yay saniyesi cinsinden alınırsa (1″ = $4.848\times10^{-6}$), çarpan yay saniyesi başına 53.4 mm olur. Bunu $h_2=0.62$ ve $2l_2=0.167$ ile çarparak (2 çarpanı $\sin2\theta$ fonksiyonunun türevinden gelir) 33 mm ve 9 mm buluruz:

```math
\begin{aligned}
u_r &= -33\,\sin2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\ \text{mm}\\
u_{\text{güney}} &= -9\,\cos2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\ \text{mm}\\
u_{\text{doğu}} &= +9\,\cos\theta\,(m_1\sin\lambda_g-m_2\cos\lambda_g)\ \text{mm}
\end{aligned} \tag{12.15}
```

Bunlar konvansiyonlardaki formüllerdir ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm). Kutbun $x_p$, $y_p$ koordinatları yer dönme parametreleri dosyalarından alınır. Bu koordinatlarda $y$ ekseni 90° *batıya* yönelir. Ayrıca koordinatlar bir ortalama kutuptan başlayarak sayılır, çünkü kalıcı bir yer değiştirmenin noktanın koordinatları içinde yer alması istenir:

```math
m_1 = x_p-x_s(t),\qquad m_2=-(y_p-y_s(t)) . \tag{12.16}
```

**Seküler kutup** (secular pole) bir doğru boyunca ilerler: $x_s=55.0+1.677 (t-2000)$, $y_s=320.5+3.460 (t-2000)$ mili yay saniyesi, $t$ yıl cinsinden. Bu tanım 2018'de, 2010'a kadar kübik, sonrasında doğrusal olan daha eski bir formülün yerini aldı. Bu değişiklik önemlidir: yazılımda ve ürünlerde farklı ortalama kutuplar kullanılırsa koordinatlarda yavaşça büyüyen bir fark doğar. Seküler kutuptan 0.3″ uzaktaki bir kutup için yükseklik 10 mm'ye kadar değişir.

```python
def pole_tide(lat, lon, xp, yp, year):
    """East, north, up [mm]; pole coordinates in arc seconds."""
    m1 = xp - (55.0 + 1.677 * (year - 2000)) / 1000
    m2 = -(yp - (320.5 + 3.460 * (year - 2000)) / 1000)
    theta, a, b = np.pi / 2 - lat, m1 * np.cos(lon) + m2 * np.sin(lon), m1 * np.sin(lon) - m2 * np.cos(lon)
    return np.array([9 * np.cos(theta) * b, 9 * np.cos(2 * theta) * a, -33 * np.sin(2 * theta) * a])

omega, g = 7.292115e-5, 9.80
arcsec = np.pi / 180 / 3600
print(f"factor {1000 * omega**2 * 6371e3**2 / (2 * g) * arcsec:.1f} mm per arc second")
print("pole tide (east, north, up):", np.round(pole_tide(lat, lon, 0.250, 0.150, 2024.27), 2), "mm")

from pygnsslab.models import tides
own = frame @ tides.pole_tide(station, np.datetime64("2024-04-09"), 0.250 * arcsec, 0.150 * arcsec)
print("pygnsslab                  :", np.round(1000 * own, 2), "mm")
```

```text
factor 53.4 mm per arc second
pole tide (east, north, up): [-1.53  0.11 -6.13] mm
pygnsslab                  : [-1.53  0.1  -6.13] mm
```

(Yazılım yer değiştirmeyi elipsoidin normali boyunca, örnek ise yarıçap boyunca hesaplar; bu büyüklükteki etkilerde bunun önemi yoktur.) Kutup hareketi, yıllık bir salınım ile periyodu yaklaşık 14 ay olan serbest salınımdan oluşur ([Kouba, 2015][kouba-2015], 5.2.2 kısmı). İkisi girişim yapar; bu yüzden kutup gelgiti yaklaşık altı yıllık bir döngüyle büyür ve yeniden küçülür.

## 12.9 Okyanus gelgiti yüklemesi

Okyanusların gelgit kuvvetlerine verdiği karşılık, katı Yer'inkinden çok daha karmaşıktır. Kıtalar suyu durdurur, havzalar ve körfezler rezonansa girer. Gelgit bazı kıyılarda 10 m'yi bulur, bazılarında neredeyse fark edilmez. Bütün bu suyun ağırlığı vardır: bir metre su, her metrekareye $10^4$ N ile basar; bu, atmosferin onda biri kadardır. **Yer kabuğu, üzerindeki su kabarınca çöker, su çekilince yükselir.** Bu, 12.4 kısmında ele aldığımız doğrudan Ay etkisi değil, ikinci ve dolaylı bir etkidir.

Biçim değişimi iki adımda hesaplanır.

1. Sismoloji ve elastisite kuramı, bir noktaya 1 kg'lık bir kütle konduğunda yüzeyin nasıl hareket edeceği sorusunu yanıtlar. Yanıt yalnızca uzaklığa bağlıdır ve buna **Green fonksiyonu** denir. Zemin yükün yakınında çöker ve yüke doğru çekilir. Etki, kabaca uzaklığın tersiyle azalır.
2. Bir okyanus gelgiti modeli, suyun her yerdeki ve her andaki yüksekliğini her harmonik için bir harita olarak verir. [Lyard vd. (2021)][lyard-2021], uydu altimetresi ve hidrodinamikten elde edilmiş çağdaş bir modeli anlatır. Bir istasyonun yer değiştirmesi, okyanusların bütün yüzey elemanları üzerinden alınan toplamdır:

   ```math
   u(\mathbf r,t) = \rho_w\int_{\text{okyanuslar}}G\bigl(\psi(\mathbf r,\mathbf r')\bigr)\,\mathcal Z(\mathbf r',t)\,dA' \tag{12.17}
   ```

   Burada $\rho_w$ suyun yoğunluğu, $\mathcal Z$ gelgitin yüksekliği, $\psi$ uzaklık, $G$ Green fonksiyonudur.

[Scherneck (1991)][scherneck-1991] ile [Bos ve Scherneck (2013)][bos-scherneck-2013] bu hesabı açıklar. Kullanıcının hesabı kendisinin yapması gerekmez. Karşılık doğrusal olduğu için belli bir frekanstaki gelgit, aynı frekansta bir yer değiştirmeye yol açar. Her istasyon ve her harmonik için, üç bileşenin her birinde bir $A$ genliğini ve bir $\phi$ faz gecikmesini bilmek yeterlidir. İnternetteki servisler bunları istenen her yer için hesaplar ([Bos ve Scherneck, 2026][bos-scherneck-2026]). Sonuç **BLQ** formatında gelir: on birer sayılık altı satır; önce *yukarı, batı, güney* yönlerindeki metre cinsinden genlikler, sonra derece cinsinden fazlar. On bir harmonik şunlardır:

| | $M_2$ | $S_2$ | $N_2$ | $K_2$ | $K_1$ | $O_1$ | $P_1$ | $Q_1$ | $M_f$ | $M_m$ | $S_{sa}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| periyot | 12.42 h | 12.00 h | 12.66 h | 11.97 h | 23.93 h | 25.82 h | 24.07 h | 26.87 h | 13.66 d | 27.55 d | 182.6 d |
| kaynak | Ay | Güneş | Ay, uzaklık | ikisi, deklinasyon | ikisi, deklinasyon | Ay | Güneş | Ay, uzaklık | Ay, deklinasyon | Ay, uzaklık | Güneş, deklinasyon |

Bir bileşendeki yer değiştirme şöyledir ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm):

```math
u(t) = \sum_{j=1}^{11}A_j\cos\bigl(\chi_j(t)-\phi_j\bigr) . \tag{12.18}
```

**Astronomik argüman** $\chi_j(t)$, harmoniğin Greenwich'teki fazıdır. Düzgün değişen yalnızca birkaç açının birleşimidir: güneş zamanı $t$ ile Ay'ın $s$, Güneş'in $h$ ve Ay'ın yerberisinin $p$ ortalama boylamları. $M_2$ için olanı türetelim. Ortalama Güneş, Greenwich meridyeninden 24 h'de bir geçer; saat açısı $15^\circ t$ olur (gece yarısından başlayarak sayılır; iki katı alınan açı için bu fark etmez). Ay, gökyüzünde Güneş'in $s-h$ kadar gerisinde kalır. Bu yüzden saat açısı $15^\circ t+h-s$ olur. Yarım günlük gelgitte bu açının iki katı yer alır:

```math
\chi_{M_2} = 2\,(15^\circ/\text h\cdot t+h-s) . \tag{12.19}
```

Açısal hız saatte $2 (15+0.0411-0.5490)=28.984^\circ$, yani periyot 12.42 h'dir. Kabarmanın her gün 50 dakika daha geç gelmesinin nedeni budur. $S_2$ için argüman yalnızca $2\cdot15^\circ t$ olur. Öbürleri $p$ açısını ya da $h$ ve $s$ açılarının katlarını, ayrıca konvansiyonun parçası olan 90°'nin sabit katlarını içerir.

(12.18) ile yapılan bir hesap, 18.6 yılda bir kez dönen Ay yörünge düzleminin etkisini göz ardı eder. Bu etki, bazı Ay harmoniklerinin genliğini %4'ten ($M_2$) %19'a ($O_1$) kadar ve daha fazla değiştirir. Yüzlerce küçük harmonik de göz ardı edilir. Yüklemenin büyük olduğu istasyonlarda bu, birkaç milimetrelik hatalara yol açar. Daha eksiksiz bir hesap, küçük harmonikleri büyüklerden enterpolasyonla bulur ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm).

```python
#              rate [rad/s]  h   s   p   constant [cycles]
ARGUMENTS = np.array([[1.40519e-4, 2, -2, 0, 0], [1.45444e-4, 0, 0, 0, 0], [1.37880e-4, 2, -3, 1, 0], [1.45842e-4, 2, 0, 0, 0],
                      [0.72921e-4, 1, 0, 0, 0.25], [0.67598e-4, 1, -2, 0, -0.25], [0.72523e-4, -1, 0, 0, -0.25], [0.64959e-4, 1, -3, 1, -0.25],
                      [0.53234e-5, 0, 2, 0, 0], [0.26392e-5, 0, 1, -1, 0], [0.03982e-5, 2, 0, 0, 0]])

def ocean_loading(day, seconds, amplitude, phase):
    """Sum of the constituents; day = midnight (datetime64[D]), h, s, p are taken at midnight."""
    n = (day - np.datetime64("1975-01-01")).astype(int) + 1
    T = (27392.500528 + 1.000000035 * n) / 36525                      # Julian centuries since 1900
    h = 279.69668 + 36000.768930485 * T + 3.03e-4 * T**2
    s = 270.434358 + 481267.88314137 * T - 0.001133 * T**2 + 1.9e-6 * T**3
    p = 334.329653 + 4069.0340329577 * T - 0.010325 * T**2 - 1.2e-5 * T**3
    chi = ARGUMENTS[:, 0] * seconds + np.radians(ARGUMENTS[:, 1:4] @ [h, s, p]) + 2 * np.pi * ARGUMENTS[:, 4]
    return np.sum(amplitude * np.cos(chi - np.radians(phase)))

print("periods [h]:", np.round(2 * np.pi / ARGUMENTS[:, 0] / 3600, 2))
# invented coefficients of the size that is found at an Atlantic coast [mm, degrees]
A = np.array([42.0, 15.0, 9.0, 4.0, 4.5, 3.5, 1.5, 0.8, 0.9, 0.5, 0.4])
PHI = np.array([-60.0, -30.0, -78.0, -32.0, -70.0, -110.0, -71.0, -160.0, 10.0, 15.0, 5.0])
day = np.datetime64("2024-04-09")
height = [ocean_loading(day, 3600 * h, A, PHI) for h in range(25)]
print("height every 3 h [mm]:", np.round(height[::3], 1))

blq_amplitude, blq_phase = np.zeros((3, 11)), np.zeros((3, 11))
blq_amplitude[0], blq_phase[0] = A / 1000, PHI
t = np.datetime64("2024-04-09T06:00:18")                              # GPS time; the arguments use UTC, 18 s less
up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
print(f"at 6 h: {height[6]:.3f} mm, pygnsslab {1000 * tides.ocean_loading(station, t, blq_amplitude, blq_phase) @ up:.3f} mm")
```

```text
periods [h]: [  12.42   12.     12.66   11.97   23.93   25.82   24.07   26.87  327.86
  661.31 4383.05]
height every 3 h [mm]: [ 48.1 -46.7 -47.1  47.3  54.3 -41.4 -57.9  35.7  61.5]
at 6 h: -47.133 mm, pygnsslab -47.133 mm
```

![Bir ay boyunca okyanus yüklemesi](figures/ch12-loading.svg)

*Örnekteki uydurma katsayılarla, 30 gün boyunca okyanus yüklemesinin yol açtığı düşey yer değiştirme. $M_2$ ile $S_2$ arasındaki vuru (beat), büyük ve küçük gelgitleri oluşturur. Turuncu noktalar günlük ortalamalardır.*

pygnsslab ile ölçülen değerler ([kılavuz](../../docs/guide/ppp-corrections.md#ocean-tide-loading)): BRST istasyonunda (Brest) modellenen yükseklik 2026-11-16 günü 59 mm değişir. Düzeltme yapılmayan kinematik çözüm bu hareketi 1.03 katsayısıyla izler; düzeltmeyle bu katsayı 0.03 olur. Zenit gecikmeleri de bundan yararlanır: BRST'de CODE ile olan RMS fark 8.8 mm'den 5.0 mm'ye iner.

## 12.10 Bir günlük ortalama neden her şeyi yok etmez

Bir günde iki kabarma ve iki çekilme olduğuna göre günlük çözümün gelgit modeline ihtiyacı yoktur, diye düşünmek çekicidir. Bu, dört nedenle yanlıştır.

1. **Kalıcı gelgit.** (12.13) ile verilen ortalama yer değiştirme olduğu gibi kalır: yükseklikte 12 cm'ye kadar.
2. **Uzun periyotlar.** Periyodu iki hafta, bir ay, yarım yıl olan harmonikler bir gün içinde neredeyse hiç değişmez. Katı Yer gelgitinin günlük ortalaması bir ay içinde birkaç santimetre oynar.
3. **Bir gün, tam sayıda periyot içermez.** $\cos(\omega t-\phi)$ salınımının $\mathcal T$ süresi üzerinden alınan ortalamasının genliği şudur:

   ```math
   \frac{\sin(\omega\mathcal T/2)}{\omega\mathcal T/2} . \tag{12.20}
   ```

   $M_2$ ve 24 h için bu %3.5 eder. Kalan parçanın fazı günden güne $2\times360^\circ-24\times28.984^\circ=24.4^\circ$ kayar; böylece günlük koordinatlarda 14.8 gün periyotlu sahte bir salınım ortaya çıkar. Periyotları bir güne ve yarım güne yakın olan günlük $K_1$ ve yarım günlük $K_2$ harmonikleri, tıpkı mevsimlik hareketler gibi, bir yıl ve yarım yıl periyotlarıyla görünür ([Penna ve Stewart, 2003][penna-stewart-2003]).
4. **Kestirim, ortalama almak değildir.** Günlük çözüm, yüksekliği ambiguity'lerle ve zenit gecikmesiyle birlikte kestirir. Periyodik bir hata koordinatlara, uyduların geometrisine bağlı ağırlıklarla girer; bu geometri de bir yıldız gününden sonra yinelenir. Geriye kalan parça (12.20) değerinden büyük olabilir. [Ray vd. (2008)][ray-2008], sabit istasyonların koordinatlarındaki periyodik sinyalleri tartışır.

```python
T_day = 86400.0
for name, rate in (("M2", 1.40519e-4), ("N2", 1.37880e-4), ("O1", 0.67598e-4), ("K1", 0.72921e-4), ("Mf", 0.53234e-5)):
    x = rate * T_day / 2
    alias = 2 * np.pi / abs((rate * T_day + np.pi) % (2 * np.pi) - np.pi)
    print(f"{name}: {100 * abs(np.sin(x) / x):5.1f} % of the amplitude remains in a daily mean, apparent period {alias:5.1f} days")
days = start + np.arange(0, 365, 1 / 24)
daily = (1000 * solid_tide(station, days) @ frame[2]).reshape(-1, 24).mean(axis=1)
print(f"daily means of the solid tide in height, one year: {daily.min():.0f} to {daily.max():.0f} mm")
```

```text
M2:   3.5 % of the amplitude remains in a daily mean, apparent period  14.8 days
N2:   5.4 % of the amplitude remains in a daily mean, apparent period   9.6 days
O1:   7.5 % of the amplitude remains in a daily mean, apparent period  14.2 days
K1:   0.3 % of the amplitude remains in a daily mean, apparent period 365.5 days
Mf:  99.1 % of the amplitude remains in a daily mean, apparent period  13.7 days
daily means of the solid tide in height, one year: -60 to -15 mm
```

## 12.11 Bazlar

Komşu iki istasyon neredeyse aynı biçimde hareket eder. Bir baz için yalnız aradaki fark önemlidir. Bu fark mesafeyle büyür, çünkü $\zeta$ ve doğrultular farklılaşır:

```python
hours30 = start + np.arange(0, 30, 1 / 24)
for km in (1, 10, 100, 1000):
    other = local(lat, lon + km / (6371 * np.cos(lat)))               # east of the first station
    difference = 1000 * (solid_tide(6371e3 * other[2], hours30) @ other.T - solid_tide(station, hours30) @ frame.T)
    print(f"{km:5d} km: largest difference east {np.abs(difference[:, 0]).max():6.2f}, north {np.abs(difference[:, 1]).max():6.2f}, up {np.abs(difference[:, 2]).max():6.2f} mm")
```

```text
    1 km: largest difference east   0.03, north   0.02, up   0.08 mm
   10 km: largest difference east   0.28, north   0.17, up   0.77 mm
  100 km: largest difference east   2.78, north   1.69, up   7.74 mm
 1000 km: largest difference east  27.64, north  16.42, up  76.34 mm
```

10 km'de fark 1 mm'nin altında kalır. Birkaç on kilometreden sonra model gereklidir. Okyanus yüklemesi kıyıya yakın yerlerde daha hızlı değişir: kıyıdaki bir istasyon ile 100 km içerideki bir istasyon arasında santimetreler düzeyinde fark olabilir.

Hiçbir şeyin birbirini götürmediği precise point positioning'de (PPP) ise yer değiştirmenin tamamı her an önemlidir.

## 12.12 Modellenmeyenler

* **Atmosfer yüklemesi.** Yüksek basınç alanı yer kabuğunu aşağı bastırır; iç bölgelerde bu, hPa başına yaklaşık 0.3 ile 0.5 mm arasındadır. Basınç 30 hPa değişirse günler içinde yükseklikte yaklaşık 1 cm eder; [Petrov ve Boy (2004)][petrov-boy-2004] 2 cm'ye kadar değerler buldu. Denize yakın yerlerde etki daha küçüktür, çünkü yüksek basıncın altındaki su yana çekilir.
* **Hidrolojik yükleme.** Yağmur, kar, yeraltı suyu ve göller: Avrupa'da yıllık periyotla birkaç milimetre, Amazon havzasında veya muson bölgelerinde birkaç santimetre ([van Dam vd., 2001][van-dam-2001]).
* **Gelgit dışı okyanus yüklemesi.** Rüzgâr ve akıntılar suyu yığar: sığ denizlerin yakınında birkaç milimetre.

Bu etkiler düzensizdir; bu yüzden bilinen salınımların toplamı olarak yazılamazlar. O güne ait hava ve su verileri gerekir. IERS Konvansiyonları bunların ölçü düzeyinde düzeltilmesini önermez; yalnız hava basıncının düzenli günlük ve yarım günlük değişimi için bir model verir, ki bu yaklaşık 1 mm'lik bir etkidir ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm). Düzensiz etkiler koordinatlarda kalır; bir pilyenin ısıl genleşmesi gibi başka hareketler de öyle. Zaman serilerinde çoğunlukla yükseklikte görülen yıllık bir salınım ve günler boyunca korelasyonlu bir saçılma olarak ortaya çıkarlar. Bunlarla nasıl başa çıkıldığını [24. bölüm](24-time-series.md) gösterir. Yorumlarken bunların "hata" olmadığını bilmek yararlıdır: istasyon gerçekten hareket etmiştir.

## 12.13 Sık yapılan hatalar

* **Yanlış işaret.** Anlık konumu bulmak için yer değiştirme, nokta işaretinin koordinatlarına eklenir. Sonuca eklenmez.
* **Gelgitsiz ve ortalama gelgitli koordinatları karıştırmak**: yükseklikte santimetreler.
* **Ay ve Güneş'i inersiyal sistemde,** istasyonu Dünya'ya bağlı sistemde almak. $\hat{\mathbf r}\cdot\hat{\mathbf r}_b$ skaler çarpımı için ikisi de aynı sistemde olmalıdır. Zamanda bir saatlik hata gelgiti 15° döndürür; bu da birkaç santimetre eder.
* **BLQ dosyalarının bileşenleri.** Bunlar yukarı, *batı*, *güney* yönleridir.
* **Okyanus yüklemesini denizin gelgiti sanmak.** Bu, zeminin hareketidir ve kıyıdan uzakta da vardır.
* **İki kez düzeltmek.** Bazı ürünler yer değiştirmelerin bir bölümünü zaten içerir; örneğin okyanus yüklemesi katsayılarındaki Dünya'nın kütle merkezi düzeltmesi böyledir. Katsayılar ile yörüngeler birbirine uymalıdır.

## Özet

* Gelgit kuvveti, bir noktadaki çekim ile Dünya'nın merkezindeki çekim arasındaki farktır. $1/d^3$ ile azalır ve iki kabarıklık oluşturur. Güneş'in payı Ay'ınkinin yarısıdır.
* Potansiyelin 2. dereceden terimi $g$ ile bölünürse denge gelgiti bulunur: $\mathcal H_bP_2(\cos\zeta)$; genliği 0.36 m (Ay) ve 0.16 m (Güneş). Katı Yer bunu $h_2=0.61$ ve $l_2=0.085$ ile izler.
* Yer değiştirme vektörü (12.7) denklemidir; buna 3. derece (2 mm) ve başlıca $K_1$ için olan rezonans düzeltmesi (12 mm'ye kadar) eklenir.
* Gelgitin ortalaması sıfır değildir. ITRF koordinatları gelgitsizdir: yer değiştirmenin tamamı, ortalamasıyla birlikte, düzeltmedir.
* Kutup gelgiti, merkezkaç potansiyelinin değişmesinden doğar: yay saniyesi başına 33 mm ve 9 mm.
* Okyanus yüklemesi, genlikleri ve fazları BLQ dosyalarından alınan on bir salınımın toplamıdır.
* Günlük ortalama ne kalıcı ve uzun periyotlu parçaları ne de kısa periyotluların tamamını yok eder. $M_2$ geride 14.8 günlük, $K_1$ ise bir yıllık görünür bir periyot bırakır.
* Atmosferin ve suyun yüklemesi düzeltilmez, zaman serilerinde görünür.

## Alıştırmalar

**12.1** Venüs'ün en yakın olduğu uzaklıkta (kütlesi 0.815 Dünya kütlesi, uzaklığı $4.1\times10^{10}$ m) yol açtığı gelgit ivmesini, Ay'ınkine oranla hesaplayın.

**12.2** Ay'ın uzaklığı 356 500 km ile 406 700 km arasında değişir. Gelgit bununla hangi oranda değişir?

**12.3** (12.3) açılımının $r/d$ oranında ikinci dereceye kadar olan terimlerini doğrulayın.

**12.4** (12.11) denklemini $\cos\zeta=\sin\varphi\sin\delta+\cos\varphi\cos\delta\cos H$ eşitliğinden türetin.

**12.5** Ay, ekvatordaki bir istasyonun zenitinde, Güneş ise ufkunda bulunuyor. (12.7) ile, $\mathcal H=0.358$ m ve 0.165 m alarak düşey ve yatay yer değiştirmeyi hesaplayın. Güneş de zenite gelirse ne değişir?

**12.6** Gelgitsiz bir sistemde, 60° enlemindeki bir yükseklik 1234.567 m'dir. Ortalama gelgitli yükseklik kaçtır? Yalnız kalıcı gelgit nedeniyle, 60°'deki bir istasyon ile 45°'deki bir istasyon arasında iki sistemde hangi yükseklik farkı ortaya çıkar?

**12.7** (12.15) ile: yükseklikteki kutup gelgiti hangi enlemlerde en büyük, hangi enlemlerde sıfırdır? Kutup seküler kutuptan 0.4″ uzaktaysa olabilecek en büyük düşey yer değiştirmeyi hesaplayın.

**12.8** (Bilgisayar) Kendi bulunduğunuz yerdeki katı Yer gelgitini bir ay boyunca her saat için hesaplayın. $M_2$, $S_2$, $O_1$ ve $K_1$ genliklerini sinüs ve kosinüs terimleriyle en küçük kareler yöntemini kullanarak belirleyin. $K_1$ ile $P_1$ bir ayda neden birbirinden ayrılamaz?

## Nerede kullanılıyor

* `pygnsslab.models.tides`: `solid_earth_tide` (12.7'den 12.10'a kadar; `remove_permanent` ile 12.13 de), `pole_tide` ve `mean_pole` (12.15, 12.16; daha eski ortalama kutup da seçilebilir), `ocean_loading` (12.18).
* `pygnsslab.orbits.sunmoon`: 12.5 kısmındaki gibi Güneş ve Ay konumları. `pygnsslab.io.blq`: katsayıları okuyan modül.
* `pygnsslab.positioning.ppp` her epokta üç yer değiştirmeyi nokta işaretinin koordinatlarına ekler. Kutup gelgiti yer dönme parametreleri dosyası, okyanus yüklemesi BLQ dosyası ister; bunlar yoksa düzeltme atlanır.
* Bağıl konumlama, iki istasyonun katı Yer gelgitleri arasındaki farkı uygular.
* `solid_earth_tide`, faz dışı parçalarıyla birlikte 1. adımı ve konvansiyonların 7.3a ve 7.3b tablolarındaki sayılarla 2. adımı içerir. Bir yıl boyunca, beş enlemde, bağımsız bir programdan (pyTMD 3.1.0) en çok 0.2 mm farklıdır. Okyanus yüklemesindeki basitleştirme: 18.6 yıllık modülasyon olmadan on bir harmonik. Atmosfer yüklemesi ve hidrolojik yükleme modellenmez.

## Okuma önerileri

* [Petit ve Luzum (2010)][petit-luzum-2010], 7. bölüm: bütün yer değiştirmeler için konvansiyonlar ve 2. adımın tamamı.
* [Mathews vd. (1997)][mathews-1997]: Love sayıları, enleme ve frekansa bağlılıkları.
* [Montenbruck ve Gill (2000)][montenbruck-gill-2000]: Güneş'in ve Ay'ın konumları.
* [Scherneck (1991)][scherneck-1991], [Bos ve Scherneck (2013)][bos-scherneck-2013]: okyanus yüklemesi ve Green fonksiyonları. [Bos ve Scherneck (2026)][bos-scherneck-2026]: katsayı servisi. [Lyard vd. (2021)][lyard-2021]: bir okyanus gelgiti modeli.
* [Ray vd. (2008)][ray-2008]: koordinat serilerindeki periyodik sinyaller.

[bos-scherneck-2013]: appendix-e-bibliography.md#bos-scherneck-2013
[bos-scherneck-2026]: appendix-e-bibliography.md#bos-scherneck-2026
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[lyard-2021]: appendix-e-bibliography.md#lyard-2021
[mathews-1997]: appendix-e-bibliography.md#mathews-1997
[montenbruck-gill-2000]: appendix-e-bibliography.md#montenbruck-gill-2000
[penna-stewart-2003]: appendix-e-bibliography.md#penna-stewart-2003
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[petrov-boy-2004]: appendix-e-bibliography.md#petrov-boy-2004
[ray-2008]: appendix-e-bibliography.md#ray-2008
[scherneck-1991]: appendix-e-bibliography.md#scherneck-1991
[van-dam-2001]: appendix-e-bibliography.md#van-dam-2001
