# 11. Antenler, duruş, wind-up ve multipath

Mesafeleri milimetre doğruluğuyla ölçüyoruz. Ama hangi iki nokta arasındaki mesafeyi? Alıcının anteni yarım metre, uydununki bir metreden geniştir; yörünge koordinatları ise üçüncü bir noktaya, uydunun kütle merkezine aittir. Bu bölüm sinyali iki ucunda izler. Antenlerin kalibrasyonunu, uyduların uzaydaki yönelimini, dairesel polarize dalgalarda gizli olan dönmeyi ve sinyal aynı anda iki yoldan geldiğinde ne olduğunu anlatır.

Bölüm, [3. bölümün](03-coordinates.md) koordinat sistemlerine, [6. bölümün](06-signals.md) sinyallerine ve [8. bölümün](08-observation-equations.md) gözlem denklemlerine dayanır. Yüksekliğe olan etki birkaç yerde, [9.11 kısmındaki](09-troposphere.md) gibi en küçük karelerle hesaplanır.

## 11.1 Bir alıcı anteninin üç noktası

* **Nokta işareti** (marker), koordinatlarını istediğimiz noktadır: yerdeki ya da bir pilyedeki bir bulon.
* **Anten referans noktası** (antenna reference point, ARP), antenin elle dokunulup ölçülebilen bir noktasıdır; genellikle bağlantı parçasının alt yüzeyinin merkezidir. Nokta işaretinden ARP'ye giden vektör şerit metreyle ya da nivoyla ölçülür ve gözlem dosyasının başlığına *anten yüksekliği* (yukarı) ve *dışmerkezlik* (eccentricity; doğu, kuzey) olarak yazılır.
* **Faz merkezi** (phase centre), sinyalin, deyim yerindeyse, alındığı noktadır. Antenin içindedir ve ancak kalibrasyonla belirlenebilir.

İdeal bir antenin tam anlamıyla bir faz merkezi olurdu: bu noktanın çevresindeki her kürenin üzerinde fazı aynı kalırdı. Gerçek antenlerin böyle bir noktası yoktur. Onlara ait faz cephesinde birkaç milimetrelik çukurlar ve tümsekler bulunur. Ayrıca faz merkezinin yeri frekansa bağlıdır, çünkü anten, farklı dalga boylarında farklı davranan rezonans elemanlarından oluşur.

Çıkış yolu, iki parçalı bir tanımdır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 17. bölüm):

* **faz merkezi ofseti** (phase centre offset, PCO): ARP'den ortalama bir faz merkezine giden $\mathbf a$ vektörü; her frekans için ayrıdır, kuzey, doğu ve yukarı bileşenleriyle verilir;
* **faz merkezi değişimleri** (phase centre variations, PCV): yöne bağlılığın kalan kısmı için küçük $v(z,\alpha)$ düzeltmeleri; zenit açısına ve azimuta göre tablo halinde verilir.

![Nokta işareti, referans noktası ve faz merkezleri](figures/ch11-phase-centre.svg)

*Solda: bir alıcı anteninin noktaları (iki frekansın ofsetleri abartılı çizilmiştir). Sağda: IGS dosyasından bir choke ring antenin faz merkezi değişimleri, azimut üzerinden ortalama.*

PCO ile PCV arasındaki paylaşım keyfidir. PCO küçük bir $\mathbf d$ vektörü kadar kaydırılırsa bu, PCV'ye $\mathbf d\cdot\mathbf u$ eklenerek karşılanabilir. **Yalnızca toplamın anlamı vardır.** Bir kaynağın PCO'sunu başka bir kaynağın PCV'siyle asla birleştirmeyin. Ayrıca PCV herhangi bir sabit içerebilir, çünkü bir sabit saatten ayırt edilemez. Uzlaşım gereği zenitte $v=0$ alınır.

## 11.2 Alıcı düzeltmesi ve işareti

$\mathbf u$, alıcıdan uyduya yönelen ve yerel koordinatlarda (kuzey, doğu, yukarı) yazılan birim vektör olsun:

```math
\mathbf u = (\cos E\cos\alpha,\ \cos E\sin\alpha,\ \sin E)^\top . \tag{11.1}
```

ARP'den uyduya olan $\rho$ uzaklığını hesaplıyoruz. Sinyalin yolu ise $\mathbf a$ kadar kaymış olan faz merkezinde biter. Uydu çok uzakta olduğundan yol, $\mathbf a$'nın uydu doğrultusundaki izdüşümü kadar kısalır. ARP'nin 9 cm üstündeki bir faz merkezi, zenitten gelen bir sinyalin yolunu 9 cm kısaltır. Buradan:

```math
\rho_{\text{faz merkezi}} = \rho-\mathbf a\cdot\mathbf u+v(z,\alpha) . \tag{11.2}
```

PCV'nin işareti bir uzlaşımdır. IGS dosyalarında pozitif bir $v$, ölçülen mesafeyi uzatır. Bu dosyaların biçimine **ANTEX** denir ([Rothacher ve Schmid, 2010][rothacher-schmid-2010]). Dosya her anten tipi için, her frekansta milimetre cinsinden PCO'yu ve genellikle zenit açısında ve azimutta 5° aralıklı bir PCV tablosunu içerir; NOAZI ile işaretli satır bütün azimutların ortalamasıdır. Tablo değerleri arasında çift doğrusal (bilineer) enterpolasyon yapılır.

Anten tipine **radom**, yani koruyucu kapak da dahildir. Kapak, sinyali çok yoğun bir atmosfer gibi geciktirir. Aynı antenin radomlu ve radomsuz halleri arasında yükseklikte birkaç santimetreye varan fark olur.

Böyle tablolar nasıl ölçülür? Ya bir robot, anteni açık arazide eğip döndürür, bu sırada anten, sabit bir referans anteninin yanında gerçek uyduları izler; ya da anten yankısız bir odada bir vericinin karşısında döndürülür ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 17. bölüm). IGS, her tip için birkaç antenden elde edilen ortalama değerleri yayımlar ([Schmid vd., 2016][schmid-2016]).

Bir düzeltmeyi elle hesaplayalım.

```python
import numpy as np
from pygnsslab import io

atx = io.read_antex("tests/data/igs20_sample.atx.gz")
antenna = atx.receiver("TRM29659.00     NONE")                       # a choke ring antenna
elevation, azimuth = np.radians(27.0), np.radians(133.0)
u = np.array([np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])

total = {}
for band, code in ((1, "G01"), (2, "G02")):
    offset, table = antenna.freqs[code].pco, antenna.freqs[code].azi  # table: rows every 5 deg azimuth, columns every 5 deg zenith angle
    i, wi = 133 // 5, 133 / 5 - 133 // 5
    j, wj = 63 // 5, 63 / 5 - 63 // 5
    v = (1 - wi) * ((1 - wj) * table[i, j] + wj * table[i, j + 1]) + wi * ((1 - wj) * table[i + 1, j] + wj * table[i + 1, j + 1])
    total[band] = -offset @ u + v
    print(f"L{band}: PCO {np.round(1000 * offset, 2)} mm, -a.u = {-1000 * offset @ u:.2f} mm, PCV {1000 * v:.2f} mm, sum {1000 * total[band]:.2f} mm")
    print(f"    software: PCV {1000 * float(antenna.pcv(code, np.pi / 2 - elevation, azimuth)):.2f} mm")
f1, f2 = 1575.42e6, 1227.60e6
a1, a2 = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
print(f"ionosphere-free: {1000 * (a1 * total[1] + a2 * total[2]):.2f} mm")
```

```text
L1: PCO [ 0.45  1.07 90.51] mm, -a.u = -41.51 mm, PCV -5.95 mm, sum -47.47 mm
    software: PCV -5.95 mm
L2: PCO [  0.22   0.68 117.71] mm, -a.u = -53.75 mm, PCV -3.10 mm, sum -56.85 mm
    software: PCV -3.10 mm
ionosphere-free: -32.96 mm
```

İki frekansın düzeltmeleri, ölçüler gibi 2.546 ve $-1.546$ çarpanlarıyla birleştirilir. Ionosphere-free kombinasyonun faz merkezi, L1 ile L2'ninkilerin arasında değildir. İki ofset 91 ve 118 mm olduğu halde ARP'nin 48 mm üstündedir.

**Küçük oldukları halde faz merkezi değişimleri neden önemlidir?** Çünkü desenleri, yükseklik, saat ve zenit gecikmesi sütunları gibi, yükseklik açısına bağlıdır. Bu biçimdeki bir hata koordinatlara büyüyerek geçer. Birisi yalnızca PCO'yu kullanır, PCV'yi unutursa ne olur?

```python
def height_error(correction, mask=7.0, troposphere=True, n=2000):
    """Height error [m] caused by a neglected range effect correction(E), satellites uniform above the mask."""
    s0 = np.sin(np.radians(mask))
    s = s0 + (1 - s0) * (np.arange(n) + 0.5) / n
    columns = [-s, np.ones(n)] + ([1 / np.sqrt(s**2 + 0.0012)] if troposphere else [])   # height, clock, wet delay
    A, W = np.column_stack(columns), s**2
    return np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * correction(np.arcsin(s))))[0]

for name in ("TRM29659.00     NONE", "LEIAR20         NONE"):
    ant = atx.receiver(name)
    pcv = lambda E: a1 * ant.pcv("G01", np.pi / 2 - E) + a2 * ant.pcv("G02", np.pi / 2 - E)
    print(f"{name[:12]}: largest PCV above 7 deg {1000 * np.abs(pcv(np.radians(np.arange(7, 91)))).max():.0f} mm, height error without zenith delay "
          f"{1000 * height_error(pcv, troposphere=False):.0f} mm, with estimated zenith delay {1000 * height_error(pcv):.0f} mm")
```

```text
TRM29659.00 : largest PCV above 7 deg 13 mm, height error without zenith delay -4 mm, with estimated zenith delay -37 mm
LEIAR20     : largest PCV above 7 deg 6 mm, height error without zenith delay -4 mm, with estimated zenith delay -18 mm
```

İhmal edilen yaklaşık bir santimetrelik değişimler, zenit gecikmesi de kestirilirse yükseklikte dört santimetreye kadar çıkar. Demek ki anten modellerinin önemi son milimetreyle sınırlı değildir. *Aynı* tipten, kuzeye aynı biçimde yöneltilmiş iki anten arasındaki kısa bir bazda etki yok olur. Farklı tiplerde yok olmaz, bir metrelik mesafede bile.

## 11.3 Uydu antenleri

Analiz merkezlerinin yörüngeleri **kütle merkezinin** hareketini anlatır, çünkü hareket yasaları bu nokta için geçerlidir. Anten bundan bir ile üç metre uzaktadır. Ofset vektörü, uydunun gövdesine bağlı bir koordinat sisteminde verilir ([Rothacher ve Schmid, 2010][rothacher-schmid-2010]; [Montenbruck vd., 2015][montenbruck-2015]): $z$ antenin eksenidir ve Dünya'ya bakar, $y$ güneş panellerinin etrafında döndüğü eksendir, $x$ ise sistemi sağ elli olacak biçimde tamamlar. Bu sistemin uzayda nasıl yönlendiği bir sonraki kısmın konusudur. Sistemin birim vektörleri $\mathbf e_x$, $\mathbf e_y$, $\mathbf e_z$ ve ofset $(a_x,a_y,a_z)$ ile faz merkezi şu noktadadır:

```math
\mathbf r^s_{\text{PC}} = \mathbf r^s+a_x\mathbf e_x+a_y\mathbf e_y+a_z\mathbf e_z = \mathbf r^s+\mathbf a^s . \tag{11.3}
```

Uydunun $\mathbf u$ boyunca, alıcıdan uzağa doğru kayması mesafeyi uzatır. Bu yüzden işaret şimdi artıdır:

```math
\rho_{\text{faz merkezi}} = \rho+\mathbf a^s\cdot\mathbf u+v^s(\eta) . \tag{11.4}
```

Değişimler **nadir açısına** ($\eta$) bağlıdır: uyduda, Dünya'nın merkezine giden doğrultu ile alıcıya giden doğrultu arasındaki açı. Dünya merkezi, alıcı ve uydunun oluşturduğu üçgende sinüs teoremi şunu verir:

```math
\sin\eta = \frac{R}{r^s}\cos E . \tag{11.5}
```

$r^s=26\ 560$ km olan GPS'te en büyük değer 13.9°'dir. Dünya üzerindeki bütün alıcılar dar bir koninin içinde görünür.

**z ofseti neredeyse bir saat hatasıdır.** Ofset bakış doğrultusuna neredeyse paraleldir: $\mathbf a^s\cdot\mathbf u\approx-a_z\cos\eta$ ve $\cos\eta$, 1 ile 0.971 arasındadır. Demek ki bir $\delta a_z$ hatasını bütün alıcılar neredeyse aynı mesafe değişimi olarak görür; uydu saatindeki bir hata da aynısını yapar. Geriye kalan, $\delta a_z$'nin en çok %3'ü kadar olan kısım ise yükseklik açısına bağlıdır ve yüksekliğe geçer:

```python
eta = lambda E: np.arcsin(6371 / 26560 * np.cos(E))
effect = height_error(lambda E: -1.0 * np.cos(eta(E)))
print(f"z offset of all satellites wrong by 1 m: height changes by {1000 * effect:.0f} mm")
```

```text
z offset of all satellites wrong by 1 m: height changes by 49 mm
```

Bütün uydulardaki 1 m'lik ortak bir hata bütün yükseklikleri 5 cm, yani bütün ağın ölçeğini yaklaşık $10^9$'da 8 oranında değiştirir ([Zhu vd., 2003][zhu-2003]). Bu yüzden uydu ofsetlerini tek tek kullanıcılar ölçmez. Bunlar, ölçeği sabitleyen bir referans çerçevesiyle birlikte global ağlardan kestirilir.

**Yörüngeler, saatler ve anten dosyası bir bütündür.** Analiz merkezi, uydu saatlerini belirli bir ofset takımıyla kestirmiştir. Kullanıcı başka değerler alırsa aradaki $\delta a_z$ farkı kendi ölçülerinde ortaya çıkar. Float çözüm için bu ciddi bir sorun değildir: sabit bir değer ambiguity'ye gider. Ama bir tam sayıya sabitlenecek ambiguity yabancı sabitler içermemelidir. Uygulamadan bir örnek: GPS uydusu G28'in ofsetleri Nisan 2024'ten sonra değiştirildi.

```python
old = io.read_antex("tests/data/igs20_2309_satellites_sample.atx.gz")
day = np.datetime64("2024-04-09")
change = [atx.satellite("G28", day).pco(code)[2] - old.satellite("G28", day).pco(code)[2] for code in ("G01", "G02")]
total_change = a1 * change[0] + a2 * change[1]
narrow_lane = 299792458 / (f1 + f2)
print(f"change of the z offset: L1 {1000 * change[0]:.1f} mm, L2 {1000 * change[1]:.1f} mm, ionosphere-free {1000 * total_change:.0f} mm = {total_change / narrow_lane:.2f} narrow-lane cycles")
```

```text
change of the z offset: L1 16.0 mm, L2 8.9 mm, ionosphere-free 27 mm = 0.25 narrow-lane cycles
```

Çeyrek çevrim, bu uydunun ambiguity'lerini kullanılamaz hale getirmeye yeter ([19. bölüm](19-ppp-ar.md)). Bu yüzden, en azından uydular için, anten dosyasının ürünler hesaplandığı sırada geçerli olan sürümü kullanılır ([Kouba, 2015][kouba-2015], 5.3.3 kısmı).

## 11.4 Uydu kendini nasıl yönlendirir: yaw steering

Bir navigasyon uydusunun iki görevi vardır. Anteni Dünya'ya, güneş panelleri Güneş'e bakmalıdır. Paneller yalnızca bir eksen, $y$ ekseni etrafında dönebilir. İki koşul birlikte yönelimi tümüyle belirler.

1. Anten Dünya'nın merkezine bakar:

   ```math
   \mathbf e_z = -\frac{\mathbf r^s}{\lVert\mathbf r^s\rVert} . \tag{11.6}
   ```
2. Paneller, ancak eksenleri uydudan Güneş'e giden $\mathbf e_\odot$ doğrultusuna dikse Güneş'i tam karşılarına alacak biçimde döndürülebilir. $y$ ekseni $\mathbf e_z$'ye de diktir. İki vektöre birden dik olan vektör, bunların vektörel çarpımıdır:

   ```math
   \mathbf e_y = \frac{\mathbf e_z\times\mathbf e_\odot}{\lVert\mathbf e_z\times\mathbf e_\odot\rVert} . \tag{11.7}
   ```
3. Üçüncü eksen sistemi tamamlar: $\mathbf e_x=\mathbf e_y\times\mathbf e_z$. Dünya, uydu ve Güneş'in düzleminde bulunur ve Güneş'in olduğu tarafa bakar.

Uydu bu yönelimi korumak için sürekli olarak $z$ ekseni etrafında dönmek zorundadır. Buna **yaw steering** denir ([Bar-Sever, 1996][bar-sever-1996]; [Montenbruck vd., 2015][montenbruck-2015]). Ne kadar döndüğünü görmek için iki açı kullanırız. **Beta açısı** $\beta$, Güneş'in yörünge düzleminin üstündeki yükseklik açısıdır. $\mu$ açısı ise uydunun yörüngesindeki yeridir ve *yörünge gece yarısından* (orbit midnight), yani Güneş'e en uzak noktadan başlayarak sayılır. $\mu=180^\circ$ *yörünge öğlesidir* (orbit noon).

$\mathbf t$ hareket yönü, $\mathbf h$ yörüngenin normali, $\hat{\mathbf r}$ radyal yön olsun. Güneş doğrultusunun bu eksenlerdeki bileşenlerini istiyoruz. Güneş o kadar uzaktadır ki uydudan görünen doğrultusu Dünya'dan görünenle aynıdır. Bunun yörünge düzlemindeki kısmı $\cos\beta$ uzunluğundadır ve Dünya'dan yörünge öğlesine doğru, yani gece yarısında $\hat{\mathbf r}$'nin tersine bakar. Uydu $\mu$ kadar ilerlediğinde:

```math
\mathbf e_\odot\cdot\hat{\mathbf r} = -\cos\beta\cos\mu,\qquad \mathbf e_\odot\cdot\mathbf t=\cos\beta\sin\mu,\qquad \mathbf e_\odot\cdot\mathbf h=\sin\beta .
```

$x$ ekseni, $\mathbf e_\odot$'un $\mathbf e_z=-\hat{\mathbf r}$'ye dik olan kısmıdır, dolayısıyla $\cos\beta\sin\mu \mathbf t+\sin\beta \mathbf h$ doğrultusundadır. **Yaw açısı** $\psi$, $\mathbf t$'den $\mathbf e_x$'e olan açıdır ve $\mathbf e_z$ etrafında sağ el kuralına göre sayılır. Bu yönde ikinci eksen $\mathbf e_z\times\mathbf t=-\mathbf h$'dir; buradan:

```math
\psi = \mathrm{atan2}(-\tan\beta,\ \sin\mu) . \tag{11.8}
```

```python
unit = lambda v: v / np.linalg.norm(v, axis=-1, keepdims=True)

def attitude(sat, sun):
    ez = -unit(sat)
    ey = unit(np.cross(ez, unit(sun - sat)))
    return np.cross(ey, ez), ey, ez

from pygnsslab.models.satellite import nominal_attitude

beta = np.radians(20.0)
sun = 1.496e11 * np.array([-np.cos(beta), 0, np.sin(beta)])           # orbit in the x-y plane, midnight at +x
mu = np.radians([10.0, 60.0, 150.0, 200.0, 300.0])
sat = 26560e3 * np.stack([np.cos(mu), np.sin(mu), 0 * mu], axis=1)
ex, ey, ez = attitude(sat, sun)
along = np.stack([-np.sin(mu), np.cos(mu), 0 * mu], axis=1)
psi = np.degrees(np.arctan2(np.sum(ex * np.cross(ez, along), axis=1), np.sum(ex * along, axis=1)))
print("from the axes ", np.round(psi, 2))
print("formula (11.8)", np.round(np.degrees(np.arctan2(-np.tan(beta), np.sin(mu))), 2))
print("same axes as pygnsslab:", all(np.allclose(a, b, atol=1e-12) for a, b in zip((ex, ey, ez), nominal_attitude(sat, sun))))
```

```text
from the axes  [ -64.49  -22.8   -36.05 -133.22 -157.2 ]
formula (11.8) [ -64.49  -22.8   -36.05 -133.22 -157.2 ]
same axes as pygnsslab: True
```

## 11.5 Noon turn, midnight turn ve tutulmalar

$\beta$ büyükse yaw açısı yumuşak biçimde salınır. $\beta$ küçükse uzun süre 0° ya da 180° yakınında kalır, öğle ve gece yarısı yakınında ise neredeyse 180° değişir. Dönme hızı, (11.8)'in zamana göre türevinden çıkar:

```math
\dot\psi = \dot\mu\,\frac{\tan\beta\cos\mu}{\sin^2\mu+\tan^2\beta},\qquad \lvert\dot\psi\rvert_{\max} = \frac{\dot\mu}{\lvert\tan\beta\rvert}\ \text{öğle ve gece yarısında.} \tag{11.9}
```

![Uydunun yörüngesi boyunca yönelimi ve yaw açısı](figures/ch11-yaw.svg)

*Solda: yukarıdan görünen yörünge; küçük, pozitif bir beta açısı için $x$ ekseni (turuncu), $z$ ekseni (siyah) ve paneller (mavi). Öğlede ve gece yarısında $x$ ekseni sayfadan dışarı bakar; bir taraftan öbür tarafa geçmek zorundadır. Dünya'nın gölgesi gridir. Sağda: üç beta açısı için yaw açısı (11.8).*

Bir GPS uydusu $\dot\mu=0.0084$°/s ile ilerler. $\beta=1^\circ$ için 0.48°/s ile dönmesi gerekirdi. Oysa tepki tekerleri (reaction wheel), tipe bağlı olarak ancak 0.1 ile 0.2°/s arasında bir hıza yeter ([Kouba, 2009][kouba-2009]). Bu yüzden $\lvert\beta\rvert$ birkaç dereceden küçükse uydu **noon turn** (öğle dönüşü) ve **midnight turn** (gece yarısı dönüşü) sırasında birkaç dakikadan yarım saate kadar geride kalır ve gerçek yönelimi (11.8)'den 180°'ye varan ölçüde ayrılır.

Gece yarısında bir sorun daha vardır. Uydu Dünya'nın gölgesinde olabilir. Bunun için uydunun doğrultusu ile Güneş'in tam tersi doğrultu arasındaki açının, Dünya'nın açısal yarıçapından, $\arcsin(6378/26560)=13.9^\circ$'den küçük olması gerekir:

```math
\cos\beta\cos\mu > \cos13.9^\circ \quad(\text{silindirik gölge}). \tag{11.10}
```

Bu yalnızca $\lvert\beta\rvert<13.9^\circ$ iken, yılda birkaç haftalık iki *tutulma mevsiminde* olur ve en çok 55 dakika sürer. Karanlıkta Güneş algılayıcıları hiçbir şey görmez ve uydu, tipine bağlı bir iç programı izler. GPS tipleri için modelleri [Bar-Sever (1996)][bar-sever-1996] ve [Kouba (2009)][kouba-2009] geliştirmiştir; bütün sistemler için bir genel bakış ([Montenbruck vd., 2015][montenbruck-2015]) içinde bulunur.

Bazı uydular hızlı dönüşlerden tümüyle kaçınır. **Orbit-normal mode** (yörünge normali modu) denen durumda $y$ ekseni yörünge düzlemine dik kalır, yani $\psi=0$ olur. BeiDou-2 ve ilk QZSS uyduları $\lvert\beta\rvert$ küçülünce bu moda geçer, yer sabit uydular ise onu her zaman kullanır ([Montenbruck vd., 2015][montenbruck-2015]). O zaman paneller en iyi biçimde aydınlanmaz.

Yanlış bir yaw açısı ne yapar? Block IIF uydularındaki gibi 0.4 m'lik yatay bir ofset ([Montenbruck vd., 2015][montenbruck-2015]) uyduyla birlikte döner. 14°'ye varan nadir açısı altında bakıldığında mesafeyi en çok 0.4 m $\times\sin14^\circ$ = 10 cm değiştirir. Phase wind-up ise, 11.7 kısmında göreceğimiz gibi, açının tamamı kadar değişir.

## 11.6 Duruş dosyaları ve kuaterniyonlar

En güvenli yol, analiz merkezinin kendisinin kullandığı yönelimi kullanmaktır. Bu yönelim **ORBEX** dosyalarında ([Loyer vd., 2021][loyer-2021]) her uydu için 30 saniyede bir, dört sayı halinde yayımlanır: bir **kuaterniyon** (quaternion).

Uzayda bir dönmenin üç serbestlik derecesi vardır. Üç açı onu tanımlar, ama bu açılar belirli doğrultularda tanımsız kalır, tıpkı kutupta boylamın tanımsız olması gibi. Dönme matrisinin böyle noktaları yoktur, ama dokuz elemanı vardır. Kuaterniyon bu ikisinin arasında bir uzlaşmadır. Her dönme, birim vektörü $\mathbf n$ olan sabit bir eksen etrafında $\theta$ açısı kadar tek bir dönüşle yapılabilir (Euler teoremi). Buna göre şöyle yazılır:

```math
\mathbf q = (q_0,q_1,q_2,q_3) = \left(\cos\tfrac\theta2,\ n_1\sin\tfrac\theta2,\ n_2\sin\tfrac\theta2,\ n_3\sin\tfrac\theta2\right),\qquad q_0^2+q_1^2+q_2^2+q_3^2=1 . \tag{11.11}
```

Bu seçimle matriste hiç trigonometrik fonksiyon kalmaz. Bir $\mathbf v$ vektörünün $\mathbf n$ etrafında dönmesi için, bir çizimden doğrudan okunabilen Rodrigues formülünden yola çıkıyoruz: $\mathbf n$ boyunca olan kısım kalır, ona dik olan kısım döner.

```math
\mathbf v' = \cos\theta\,\mathbf v+\sin\theta\,(\mathbf n\times\mathbf v)+(1-\cos\theta)\,\mathbf n\,(\mathbf n\cdot\mathbf v) .
```

$\mathbf p=(q_1,q_2,q_3)=\mathbf n\sin\frac\theta2$ olsun. Yarım açı formülleri $\cos\theta=q_0^2-\mathbf p\cdot\mathbf p$, $\sin\theta \mathbf n=2q_0 \mathbf p$ ve $(1-\cos\theta) \mathbf n (\mathbf n\cdot\mathbf v)=2\mathbf p (\mathbf p\cdot\mathbf v)$ verir. Yarım açının ortaya çıkmasının nedeni budur. Artık her şey dört sayının ikinci dereceden ifadesidir, $\mathbf v'=(q_0^2-\mathbf p\cdot\mathbf p) \mathbf v+2q_0 \mathbf p\times\mathbf v+2\mathbf p (\mathbf p\cdot\mathbf v)$; bileşenlerle $\mathbf v'=\mathbf M\mathbf v$ yazılır ve matris şudur:

```math
\mathbf M(\mathbf q) = \begin{pmatrix}
q_0^2+q_1^2-q_2^2-q_3^2 & 2(q_1q_2-q_0q_3) & 2(q_1q_3+q_0q_2)\\
2(q_1q_2+q_0q_3) & q_0^2-q_1^2+q_2^2-q_3^2 & 2(q_2q_3-q_0q_1)\\
2(q_1q_3-q_0q_2) & 2(q_2q_3+q_0q_1) & q_0^2-q_1^2-q_2^2+q_3^2
\end{pmatrix} . \tag{11.12}
```

Bu matris bir vektörü $\mathbf n$ etrafında $\theta$ kadar döndürür. Uygulamada iki özellik önemlidir.

* **$\mathbf q$ ile $-\mathbf q$ aynı dönmedir**, çünkü bütün terimler ikinci derecedendir. Bir dosyanın art arda gelen iki epoku ters işaretli olabilir. Aralarında enterpolasyon yapmadan önce işaretler karşılaştırılmalıdır: $\mathbf q_a\cdot\mathbf q_b$ skaler çarpımı eksiyse birinin işareti çevrilir. O zaman doğrusal enterpolasyon ve ardından uzunluğu 1'e normlamak 30 s'lik aralıklar için yeterlidir.
* **Dönmenin yönü bir uzlaşım meselesidir.** ORBEX dosyasındaki kuaterniyon, yere bağlı sistemden uydunun sistemine geçişi tanımlar. Vektörler uydu sistemine $\mathbf M(\mathbf q)$ ile, geriye ise bunun transpozuyla dönüştürülür:

  ```math
  \mathbf v_{\text{body}} = \mathbf M(\mathbf q)\,\mathbf v_{\text{ECEF}},\qquad \mathbf v_{\text{ECEF}} = \mathbf M(\mathbf q)^\top\mathbf v_{\text{body}} . \tag{11.13}
  ```

  $\mathbf M^\top$'nin sütunları, yani $\mathbf M$'nin satırları, $\mathbf e_x$, $\mathbf e_y$, $\mathbf e_z$ eksenlerinin yere bağlı sistemdeki ifadeleridir.

Doğru uzlaşımı ve doğru referans sistemini sınamanın basit bir yolu vardır: $\mathbf e_z$ Dünya'nın merkezine bakmalıdır.

```python
from pygnsslab.orbits.sunmoon import sun_moon_ecef

att = io.read_orbex("tests/data/COD0OPSFIN_20241000000_ATT_sample.OBX.gz")
orbit = io.read_sp3("tests/data/COD0OPSFIN_20241000000_ORB_sample.SP3.gz")

def rotation(q):
    q0, q1, q2, q3 = q
    return np.array([[q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 - q0*q3), 2*(q1*q3 + q0*q2)],
                     [2*(q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2*(q2*q3 - q0*q1)],
                     [2*(q1*q3 - q0*q2), 2*(q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3]])

t = np.datetime64("2024-04-09T00:05:00")
r = orbit.pos[np.flatnonzero(orbit.epochs == t)[0]]
sun_now = sun_moon_ecef(t)[0]
for sat in ("G05", "G06"):
    q = att.quaternions([sat], t)[0]
    ex, ey, ez = rotation(q)                                          # rows: body axes in the Earth-fixed frame
    p = r[list(orbit.sats).index(sat)]
    nx, ny, nz = attitude(p[None, :], sun_now)
    midnight = np.degrees(np.arccos(-unit(p) @ unit(sun_now)))
    yaw = np.degrees(np.arctan2(ex @ ny[0], ex @ nx[0]))
    print(f"{sat}: q = {np.round(q, 4)}, angle(z, Earth) {np.degrees(np.arccos(min(1, ez @ nz[0]))):.3f} deg, "
          f"yaw minus nominal {yaw:5.2f} deg, {midnight:.0f} deg from the anti-solar direction")
```

```text
G05: q = [0.0887 0.0182 0.948  0.3051], angle(z, Earth) 0.000 deg, yaw minus nominal -0.00 deg, 87 deg from the anti-solar direction
G06: q = [ 0.4503 -0.4403  0.4891  0.6034], angle(z, Earth) 0.000 deg, yaw minus nominal -5.92 deg, 10 deg from the anti-solar direction
```

G05 Güneş ışığındadır ve nominal yasayı izler. G06 Dünya'nın gölgesindedir (Güneş'in tam tersi doğrultudan 13.9°'den az uzaktadır) ve yönelimi nominal yönelimden 6° farklıdır.

## 11.7 Phase wind-up

Bir alıcı alın ve antenini, yerini değiştirmeden, düşey eksen etrafında yavaşça döndürün. Bütün uyduların fazı değişir, hem de her turda tam bir çevrim. Buna **phase wind-up** denir. Nedeni sinyalin dairesel polarize olmasıdır: antendeki elektrik alanı her periyotta bir kez döner ve faz, bu dönmenin antene göre açısından başka bir şey değildir. Anten alanla birlikte dönerse alanın daha yavaş döndüğünü görür.

Uydu da döner; hem yaw steering yüzünden hem de Dünya'nın çevresinde dolandığı için. Bu yüzden wind-up, alıcıya kimse dokunmadan da ortaya çıkar.

### Geometri

Dairesel polarize bir anten, $x$ ve $y$ boyunca uzanan iki **çapraz dipol** (crossed dipoles) olarak modellenebilir; ikisi aynı sinyalle beslenir, ama $y$'deki çeyrek periyot gecikmelidir. Verici de aynı türdense ve ikisi de gelişigüzel yöneltilmişse, böyle bir alıcının ölçtüğü fazı arıyoruz ([Wu vd., 1993][wu-1993]).

$\mathbf k$, uydudan alıcıya yönelen birim vektör olsun. Yalnızca $\mathbf k$'ye dik bileşenler yayılır. $\mathbf k$'ye dik düzlemde vektörleri karmaşık sayılarla gösteriyoruz; burada $i$ ile çarpmak, $\mathbf k$ etrafında 90° dönme demektir, yani $i \mathbf v \widehat= \mathbf k\times\mathbf v$. $X'$ ve $Y'$ uydu eksenlerinin, $X$ ve $Y$ alıcı eksenlerinin izdüşümleri olsun.

Verici, $\theta=\omega t$ artı bir sabit olmak üzere, $E(t)=X'\cos\theta+Y'\sin\theta$ elektrik alanını (bu kısımda $E$ ile gösterilir) yayar. $\cos\theta=\frac12(e^{i\theta}+e^{-i\theta})$ ve $\sin\theta=\frac1{2i}(e^{i\theta}-e^{-i\theta})$ ile şunu elde ederiz:

```math
E = \tfrac12\underbrace{(X'-iY')}_{D'}\,e^{i\theta}+\tfrac12(X'+iY')\,e^{-i\theta} .
```

Birinci kısım $\mathbf k$ etrafında artı yönde döner; bu, sağ elli (right-hand) dairesel dalgadır. Anteni tam alıcıya bakan bir uydu için $Y'=iX'$, dolayısıyla $D'=2X'$ olur ve ikinci kısım yok olur. Başka doğrultularda zayıf bir sol elli (left-hand) kısım vardır; alıcılar onu bastırır, biz de hesaba katmıyoruz. ($D'$, uydunun *etkin dipolüdür* (effective dipole).)

Alıcının $z$ ekseni yukarıya, $\mathbf k$'nin tersine bakar. $\mathbf k$ etrafında artı yönde dönen bir alan önce $x$ ekseninden, çeyrek periyot sonra da *eksi* $y$ ekseninden geçer. Elektronik, ikisi birbirini güçlendirsin diye $y$ dipolünün gerilimini çeyrek periyot geciktirir. İzdüşümü $X$ olan bir dipol $\mathrm{Re}(\overline XE)$ gerilimini görür; üst çizgi karmaşık eşleniği gösterir. Çeyrek periyotluk gecikme, $e^{i\theta}$'yı $-i$ ile çarpmaktır. Toplam şudur:

```math
V = \mathrm{Re}\left[\tfrac12\left(\overline X-i\,\overline Y\right)D'e^{i\theta}\right] = \mathrm{Re}\left[\tfrac12\,\overline{D}\,D'\,e^{i\theta}\right],\qquad D=X+iY . \tag{11.14}
```

Demek ki alınan sinyalin $\arg(\overline DD')$ kadar ek bir fazı vardır; bu, $D'$'den $D$'ye olan açının eksi işaretlisidir. Alıcının faz ölçüsü ise mesafeyle, yani alınan sinyal geride kaldıkça büyüyecek biçimde tanımlanır. Bu yüzden $D'$'den $D$'ye olan açı kadar büyür.

Şimdi vektörlere geri dönelim. $\mathbf e_x$'in izdüşümü $\mathbf e_x-\mathbf k(\mathbf k\cdot\mathbf e_x)$'dir ve $iY$, $\mathbf k\times\mathbf e_y$ olur:

```math
\begin{aligned}
\mathbf D^s &= \mathbf e^s_x-\mathbf k\,(\mathbf k\cdot\mathbf e^s_x)-\mathbf k\times\mathbf e^s_y ,\\
\mathbf D_r &= \mathbf e_{x,r}-\mathbf k\,(\mathbf k\cdot\mathbf e_{x,r})+\mathbf k\times\mathbf e_{y,r} .
\end{aligned} \tag{11.15}
```

Çevrim cinsinden wind-up, ikisi arasındaki açıdır; işareti $\mathbf k$ etrafındaki dönmenin işaretidir:

```math
\omega = \mathrm{sign}\bigl(\mathbf k\cdot(\mathbf D^s\times\mathbf D_r)\bigr)\,\frac1{2\pi}\arccos\frac{\mathbf D^s\cdot\mathbf D_r}{\lVert\mathbf D^s\rVert\,\lVert\mathbf D_r\rVert} . \tag{11.16}
```

(Bu formülde $\omega$ bir frekans değil, wind-up'tır.) Sabit bir alıcıda uzlaşım gereği $\mathbf e_{x,r}$ kuzeye, $\mathbf e_{y,r}$ batıya bakar. Başka her seçim bütün uyduları aynı açı kadar değiştirir.

arccos, $-\frac12$ ile $+\frac12$ arasında değerler verir. Gerçek dönme ise sınırsız sürer; bu yüzden değeri bir önceki epokunkine en yakın yapan tam sayı eklenir:

```math
\omega_k \leftarrow \omega_k+\mathrm{round}(\omega_{k-1}-\omega_k) . \tag{11.17}
```

Mutlak tam sayı bilinmez. Ambiguity'nin içinde kaybolur.

### Etkisi

Her frekanstaki faz aynı sayıda *çevrim* değişir: $L_j\to L_j+\lambda_j\omega$. Metre olarak bu her frekansta farklıdır. Kod hiç değişmez. Kombinasyonlar için bunun anlamı şudur:

| kombinasyon | bir çevrimlik wind-up'ın etkisi |
|---|---|
| L1, L2 | 19.0 cm, 24.4 cm |
| ionosphere-free, $c/(f_1+f_2)$ | 10.7 cm |
| wide-lane $\phi_1-\phi_2$, Melbourne-Wübbena | 0 |
| geometry-free $L_1-L_2$ | −5.4 cm |

İkinci satır (10.9)'dan çıkar: $\dfrac{f_1^2\lambda_1-f_2^2\lambda_2}{f_1^2-f_2^2}=c \dfrac{f_1-f_2}{f_1^2-f_2^2}=\dfrac{c}{f_1+f_2}$.

*Alıcı* anteninin dönmesi bütün uydular için aynıdır ve fazın saati bunu üstlenir. Ama dönen bir arabada faz saati ile kod saati her turda birbirinden 10.7 cm uzaklaşır. *Uydunun* dönmesi ise her uyduda farklıdır ve düzeltilmelidir. Kısa bazlarda iki alıcı uyduyu aynı açıyla görür ve etki yok olur.

Bir uydu geçişini hesaplıyoruz.

```python
w_earth, n_orbit = 7.2921151467e-5, 2 * np.pi / 43082.0
inclination, node, lat, lon0 = np.radians([55.0, 20.0, 47.0, 60.0])
sun = 1.496e11 * unit(np.array([0.955, 0.296, 0.100]))
t = np.arange(0, 43200, 300.0)

arg = n_orbit * t                                                     # satellite on a circle, inertial frame
sat = 26560e3 * (np.cos(arg)[:, None] * np.array([np.cos(node), np.sin(node), 0])
                 + np.sin(arg)[:, None] * np.array([-np.cos(inclination) * np.sin(node), np.cos(inclination) * np.cos(node), np.sin(inclination)]))
lon = lon0 + w_earth * t                                              # the receiver turns with the Earth
up = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.full(t.size, np.sin(lat))], axis=1)
east = np.stack([-np.sin(lon), np.cos(lon), 0 * lon], axis=1)
north = np.cross(up, east)
los = unit(sat - 6371e3 * up)
el = np.degrees(np.arcsin(np.sum(los * up, axis=1)))

def windup(k, xr, yr, xs, ys):
    Ds = xs - k * np.sum(k * xs, axis=1, keepdims=True) - np.cross(k, ys)
    Dr = xr - k * np.sum(k * xr, axis=1, keepdims=True) + np.cross(k, yr)
    cosine = np.sum(unit(Ds) * unit(Dr), axis=1)
    w = np.sign(np.sum(k * np.cross(Ds, Dr), axis=1)) * np.arccos(np.clip(cosine, -1, 1)) / (2 * np.pi)
    for i in range(1, w.size):
        w[i] += np.round(w[i - 1] - w[i])
    return w

xs, ys, zs = attitude(sat, sun)
w = windup(-los, north, -east, xs, ys)
visible = np.flatnonzero(el > 5)
start = visible[0]
for i in visible[::9]:
    print(f"{(t[i] - t[start]) / 3600:4.2f} h  elevation {el[i]:5.1f}  wind-up {w[i] - w[start]:6.3f} cycles = {1000 * narrow_lane * (w[i] - w[start]):6.1f} mm")
turned = windup(-los, np.cos(1.0) * north + np.sin(1.0) * east, np.sin(1.0) * north - np.cos(1.0) * east, xs, ys)
print(f"receiver turned clockwise by 1 rad: change {(turned - w)[visible].mean():.4f} cycles (1 / 2 pi = {1 / (2 * np.pi):.4f})")
```

```text
0.00 h  elevation  18.3  wind-up  0.000 cycles =    0.0 mm
0.75 h  elevation  36.7  wind-up  0.270 cycles =   28.8 mm
1.50 h  elevation  55.3  wind-up  0.270 cycles =   28.9 mm
2.25 h  elevation  72.8  wind-up  0.250 cycles =   26.7 mm
3.00 h  elevation  78.6  wind-up  0.223 cycles =   23.9 mm
3.75 h  elevation  64.0  wind-up  0.194 cycles =   20.7 mm
4.50 h  elevation  46.6  wind-up  0.162 cycles =   17.3 mm
5.25 h  elevation  29.2  wind-up  0.122 cycles =   13.1 mm
6.00 h  elevation  12.1  wind-up -0.042 cycles =   -4.4 mm
receiver turned clockwise by 1 rad: change 0.1592 cycles (1 / 2 pi = 0.1592)
```

Bütün geçiş boyunca (tablo her dokuzuncu değeri gösterir) etki yarım çevrim, yani 5 cm'den fazla değişir. En büyük değişimler başlangıçtaki noon turn'den ve batıştan önceki midnight turn'den gelir ($\beta$ burada 5.5°'dir). Arada değişim yavaş ve düzgündür; dikkatsiz bir işlemede ambiguity'lerin, zenit gecikmesinin ve saatin içinde gizlenir. Son satır işareti doğrular: yukarıdan bakıldığında saat yönündeki bir dönüş, ölçülen fazı uzatır.

![Bir geçiş sırasında wind-up](figures/ch11-windup.svg)

*Simüle edilen geçişin wind-up'ı, çevrim olarak ve ionosphere-free fazın hatası olarak. Kesikli çizgi: $x$ ekseni hep hareket yönüne bakan bir uydu için aynısı.*

Noon turn sırasında uydu yarım saatte 180°'ye kadar döner; bu yarım çevrim, yani 5 cm'dir. Model yanlış yönde dönerse hata tam bir çevrim olur. Yaw duruşunun ambiguity çözümü için önemli olmasının ([Loyer vd., 2021][loyer-2021]) ve bir uydunun dönüşü sırasında bazen hesap dışı bırakılmasının ([Kouba, 2015][kouba-2015], 5.1.2 kısmı) nedeni budur.

## 11.8 Multipath: geometri

Bir sinyal antene doğrudan ulaşabilir, buna ek olarak yerden, bir duvardan ya da bir arabadan yansıyarak da gelebilir. Alıcı ikisinin toplamını ölçer. Buna **multipath** (çok yolluluk) denir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 15. bölüm). Hiçbir modelin gideremediği en büyük hatadır, çünkü çevrenin her ayrıntısına bağlıdır.

En basit durum, antenin $h$ kadar altındaki yansıtıcı yatay zemindir. Yansıyan ışın, zeminin $h$ kadar altındaki bir ayna anteni tarafından alınıyormuş gibi davranır. Ayna görüntüsü gerçek antenin $2h$ altındadır ve fazladan yol, bu uzaklığın ışın üzerindeki izdüşümüdür:

```math
\delta = 2h\sin E . \tag{11.18}
```

![Zeminden yansıma](figures/ch11-multipath-geometry.svg)

*Yansıyan sinyal, antenin ayna görüntüsüne geliyormuş gibi ulaşır. Yolu, turuncu parça kadar daha uzundur.*

Üç ayaklı sehpa üzerindeki bir antende ($h=1.5$ m) yol farkı 0 ile 3 m arasındadır. Bir binadan yansıyan sinyalde onlarca ya da yüzlerce metre olabilir.

### Fazın hatası

Doğrudan sinyalin genliği 1, yansıyanın genliği $a<1$, faz gecikmesi de $\theta$ olsun; bu gecikme, $2\pi\delta/\lambda$ ile yansıma sırasındaki faz sıçramasından oluşur. Toplam, karmaşık sayı olarak $1+a e^{-i\theta}$'dır. Bunun açısı fazın hatasıdır. Mesafeyi uzatan yönde şu kadardır:

```math
\tan\Delta\varphi = \frac{a\sin\theta}{1+a\cos\theta} . \tag{11.19}
```

$\theta$ bütün değerleri aldıkça $1+ae^{-i\theta}$ noktası 1'in çevresinde $a$ yarıçaplı bir çember çizer. Başlangıç noktasından bakıldığında en büyük açı çemberin teğetine aittir, dolayısıyla $\sin\Delta\varphi_{\max}=a$ olur. $a<1$ olduğundan hata her zaman 90°'den, yani **dalga boyunun dörtte birinden** küçüktür; bu L1'de 4.8 cm'dir. Doğrudan sinyal daha güçlü kaldığı sürece bu sınır aşılamaz. İyi bir noktada, tipik olarak $a=0.1$ ile, hata 3 mm'ye kadar çıkar. Ionosphere-free kombinasyonda iki frekansın hataları 2.5 ve 1.5 ile çarpılır.

### Kodun hatası

Alıcı, kodun varışını korelasyon fonksiyonunun maksimumundan bulur; bu fonksiyon, yarı genişliği bir chip $T_c$ olan bir üçgendir ([6. bölüm](06-signals.md)). Alıcı, aralarında $d$ mesafesi bulunan bir *early* (erken) ve bir *late* (geç) örneği karşılaştırır (bu mesafe de buradaki her şey gibi uzunluk birimindedir) ve ikisi eşit olana kadar bunları kaydırır. Yansıyan sinyal, $\delta$ kadar gecikmiş ve $a\cos\theta$ ile çarpılmış ikinci bir üçgen ekler.

Hata $e$ olsun. $\delta$ yaklaşık $d/2$'den küçükse early örneği iki üçgenin de yükselen, late örneği iki üçgenin de alçalan kenarındadır. $1-\lvert x\rvert/T_c$ üçgeniyle "early eşittir late" koşulu, $T_c$ ile çarpılıp eşit terimler atıldıktan sonra şöyledir:

```math
\underbrace{e}_{\text{doğrudan}}+a\cos\theta\,\underbrace{(e-\delta)}_{\text{yansıyan}}=0
\quad\Longrightarrow\quad
e = \frac{a\cos\theta}{1+a\cos\theta}\,\delta . \tag{11.20}
```

Daha uzun yol farklarında late örneği yansıyan üçgenin *yükselen* kenarındadır. O zaman yansıyan katkıların farkı sabittir ve:

```math
e = a\cos\theta\,\frac d2\qquad\left(\delta>\tfrac d2+e,\ \text{yaklaşık bir chip'e kadar}\right) . \tag{11.21}
```

Türetilmesi için 11.7 alıştırmasına bakın. Demek ki kodun hatasını örneklerin aralığı sınırlar. C/A kodunda $d$ = 1 chip (293 m) kullanan basit bir alıcı $a=0.5$ için 70 m yanılabilir. $d=0.1$ chip ile bu 7 m'dir. *Narrow correlator* (dar korelatör) düşüncesi budur ([Van Dierendonck vd., 1992][van-dierendonck-1992]). Chip hızı yüksek olan sinyallerin chip'i kısadır, dolayısıyla tehlikeli yol farklarının aralığı da daha dardır. Bir chip artı $d/2$'den, yani en çok bir buçuk chip'ten daha geç gelen yansımaların etkisi yoktur.

Üç ayaklı sehpanın altındaki zemin yansımasında $\delta$ küçüktür ve (11.20) geçerlidir: desimetrelerden bir metreye kadar. Faz hatasına oranı yaklaşık 100'dür. Faza güvenilmesinin nedeni budur.

```python
lam = 0.19029
a, h = 0.3, 1.5
E = np.radians(np.array([10, 12, 14, 20, 30, 50]))
delta = 2 * h * np.sin(E)
theta = 2 * np.pi * delta / lam
phase_error = lam / (2 * np.pi) * np.arctan2(a * np.sin(theta), 1 + a * np.cos(theta))
code_error = a * np.cos(theta) / (1 + a * np.cos(theta)) * delta
period = lam / (2 * h * np.cos(E) * 1.2e-4)                             # elevation changes by 1.2e-4 rad/s
for row in zip(np.degrees(E), delta, 1000 * phase_error, code_error, period / 60):
    print("E {:4.0f}  detour {:5.2f} m  phase error {:6.1f} mm  code error {:6.2f} m  period {:4.1f} min".format(*row))
print(f"bound of the phase error: {1000 * lam / (2 * np.pi) * np.arcsin(a):.1f} mm")
```

```text
E   10  detour  0.52 m  phase error   -9.0 mm  code error  -0.01 m  period  8.9 min
E   12  detour  0.62 m  phase error    9.2 mm  code error  -0.03 m  period  9.0 min
E   14  detour  0.73 m  phase error   -7.3 mm  code error   0.08 m  period  9.1 min
E   20  detour  1.03 m  phase error    7.3 mm  code error  -0.31 m  period  9.4 min
E   30  detour  1.50 m  phase error   -5.0 mm  code error   0.27 m  period 10.2 min
E   50  detour  2.30 m  phase error    3.3 mm  code error   0.48 m  period 13.7 min
bound of the phase error: 9.2 mm
```

### Zaman içindeki davranışı

Uydu yükselirken $\delta$ değişir ve hata salınır. $\delta$ bir dalga boyu değiştiğinde bir salınım tamamlanır. $\dot\delta=2h\cos E \dot E$ ile periyot şudur:

```math
\Pi_{\text{mp}} = \frac{\lambda}{2h\cos E\,\lvert\dot E\rvert} . \tag{11.22}
```

Üç ayaklı sehpada periyotlar yaklaşık 10 dakikadır; 50 m uzaktaki bir duvarda ise 15 saniye kadardır. Bu önemli bir sonuçtur: **yakındaki yüzeylerden gelen yansıma, birkaç dakikada ortalaması sıfıra inen bir gürültü değildir.** Bir oturum üzerinden ortalama almak, ancak oturum periyottan çok daha uzunsa yardımcı olur.

İkinci bir sonuç günlerle ilgilidir. GPS uydularının ve zeminin geometrisi bir yıldız günü sonra, yani her gün 4 dakika daha erken tekrarlanır. Dolayısıyla sabit bir istasyonun multipath'i de tekrarlanır. Birçok günün ortalamasında yok olmaz. Bundan yararlanılabilir: dünkü residual'lar 4 dakika kaydırılınca bugün için bir öngörü olur ([Genrich ve Bock, 1992][genrich-bock-1992]). Daha kesin söylemek gerekirse her uydunun kendi kayma süresi vardır ([Choi vd., 2004][choi-2004]). Galileo ancak 10 gün, BeiDou MEO 7 gün, GLONASS 8 gün sonra tekrarlanır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 8 - 10. bölümler).

![Bir geçiş sırasında multipath hataları](figures/ch11-multipath-error.svg)

*Bir uydu yükselirken, antenin 1.5 m altındaki bir zemin yansımasının yol açtığı hatalar (simülasyon; yansıyan sinyalin genliği ufukta 0.4'ten zenitte 0.05'e iner). Üstte: kod. Altta: L1 fazı.*

### Ne yardımcı olur

* **Noktanın yeri.** Yere yakın ya da yerden çok yüksek, duvarlardan ve metalden uzak bir anten. Başka hiçbir şey bu kadar yardımcı olmaz.
* **Polarizasyon.** Sinyal zemine dik açıya yakın çarparsa yansıma, sağ elli polarizasyonu sol elli polarizasyona çevirir. Bu ikincisini reddeden bir anten yansımayı bastırır. Sıyırarak gelişte, yani alçak yükseklik açılarında bu işe yaramaz.
* **Choke ring** ya da büyük bir taban plakası (ground plane). Çeyrek dalga boyundan biraz derin olan eş merkezli oluklar, dalgaların antenin yüzeyi boyunca ilerlemesini engeller ve ufkun altından gelen sinyallere duyarlılığı düşürür ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 17. bölüm).
* **Alıcı:** dar örnek aralığı ve daha gelişmiş diskriminatörler (11.21)'i azaltır, ama (11.20)'yi azaltmaz.
* **Yükseklik açısı sınırı** ve ağırlıklar.

## 11.9 Yöne bağlı hatalar

Multipath ile antenin ortak bir özelliği vardır: hataları, uyduya olan yönün bir fonksiyonudur. Sabit bir noktada bu fonksiyon neredeyse değişmez. Bu yüzden bütün bir günden sonra bile her yönde bir ortalama hata kalır ve en küçük kareler çözümü bunu koordinatların sabit bir hatasına dönüştürür.

Fazda bunlar milimetrelerdir. Kodda grup gecikmesi yöne göre değişir; bu değişimler PCV'ye benzer, ama birkaç desimetredir ([Wanninger vd., 2017][wanninger-2017]) ve çoğu kalibrasyonda bulunmaz. İki frekanslı hassas konum belirlemede kod yalnızca saatin düzeyini verir ve hataları pek önem taşımaz. *Tek* frekansla konum belirlemede ise iyonosferi ayırmak için kod ile faz arasındaki fark sürekli gereklidir ([16. bölüm](16-uncombined-ppp.md)) ve kodun yöne bağlı hataları koordinatlara girer.

pygnsslab ile ölçülen değerler (studies/single_frequency/README.md): 24 saatlik, tek frekanslı statik PPP'nin RMS hatası doğu, kuzey ve yukarı bileşenlerinde 24, 25 ve 61 mm'dir. Bazı istasyonlarda hata her gün aynıdır. Kodun yerine, iki frekansın fazlarından kurulan, multipath ve anten etkisi içermeyen bir kod konunca SUTM istasyonunun hataları 18 / −39 / −143 mm'den 3 / −6 / −8 mm'ye indi. Demek ki sınırı kodun yöne bağlı hataları belirler ve aynı türden daha çok veri yardımcı olmaz.

## 11.10 Yükseklik açısı sınırı

Alçak yükseklik açılarında birçok şey kötüleşir: antenin duyarlılığı azalır, PCV büyür, zeminden gelen multipath güçlenir, troposferin mapping'i daha belirsiz olur, sinyal zayıflar. Öte yandan zenit gecikmesini yükseklikten ayırmak için alçak uydular vazgeçilmezdir (9.11 kısmı).

Alışılmış uzlaşma iki parçalıdır. Bir *sınırın* (mask) altındaki ölçüler hiç kullanılmaz: hassas konum belirlemede 5 - 10°, navigasyonda 10 - 15°. Sınırın üstündeki ölçüler, yükseklik açısı küçüldükçe azalan bir ağırlık alır, örneğin:

```math
\sigma(E) = \frac{\sigma_0}{\sin E} . \tag{11.23}
```

## 11.11 Sık yapılan hatalar

* **Ofsetin işaretini yanlış almak.** $\mathbf u$ iki durumda da uyduya bakıyorsa alıcı ofseti çıkarılır, uydu ofseti eklenir (11.2, 11.4).
* **Kuzey, doğu, yukarı ile doğu, kuzey, yukarı sırasını karıştırmak.** ANTEX önce kuzeyi verir. Yatay ofsetler yalnızca birkaç milimetre olduğundan bu hata fark edilmez.
* **Anten tipini radomsuz yazmak** ya da başlıkta yanlış tip kullanmak: yükseklikte santimetreler. Kalibrasyon dosyası tipi hiç tanımıyorsa hiçbir şey düzeltilmez: `igs20.atx` dosyasında L1'in faz merkezi ARP'nin 9 cm üstündedir (512 antenin medyanı), %5'inde 15 cm'den fazla. Yazılım uyarır.
* **Anten yüksekliğini yanlış noktaya ölçmek,** örneğin ARP'nin yüksekliği yerine eğik yükseklik ya da faz merkezinin yüksekliği.
* **Uydu antenlerini, ürünlerinkinden farklı bir dosya sürümünden almak:** tam sayı ambiguity elde edilemez.
* **Wind-up'ı kodda da düzeltmek.** Yalnızca fazı etkiler.
* **"Uzun ölçü multipath'i giderir" sanmak.** Yalnızca salınan kısmı giderir. Sabit bir noktada sabit kısım kalır.

## Özet

* Koordinatlar nokta işaretine, ölçü faz merkezine aittir. Yol ARP, PCO ve PCV üzerinden geçer. Yalnızca PCO ile PCV'nin toplamı anlamlıdır.
* Hesaplanan mesafeye düzeltmeler: alıcı $-\mathbf a\cdot\mathbf u+v(z,\alpha)$, uydu $+\mathbf a^s\cdot\mathbf u+v^s(\eta)$; burada $\sin\eta=(R/r^s)\cos E$.
* İhmal edilen PCV yüksekliğe büyüyerek geçer. Uydu ofsetleri, yörünge ve saat ürünlerinde kullanılanlar olmalıdır.
* Yaw steering: $\mathbf e_z$ Dünya'ya bakar, $\mathbf e_y\propto\mathbf e_z\times\mathbf e_\odot$; $\psi=\mathrm{atan2}(-\tan\beta,\sin\mu)$. Küçük $\beta$ için uydu öğlede ve gece yarısında yetişemez. Duruş dosyaları yönelimi kuaterniyonlarla verir.
* Wind-up, iki antenin bakış doğrultusu etrafında birbirine göre dönmesidir; bütün frekanslarda aynı sayıda çevrimdir, GPS'in ionosphere-free fazında çevrim başına 10.7 cm, wide-lane'de sıfırdır.
* Zemin yansımasının yol farkı $2h\sin E$'dir. Faz hatası $\lambda/4$'ten küçüktür; kod hatası metrelere ulaşabilir. Periyodu dakikalar düzeyindedir ve geometriyle birlikte tekrarlanır.

## Alıştırmalar

**11.1** Bir antenin ofseti L1'de (0.6, 1.1, 90.4) mm, L2'de (0.2, 0.7, 118.0) mm'dir (kuzey, doğu, yukarı). Ionosphere-free kombinasyon ve $\frac{f_1L_1-f_2L_2}{f_1-f_2}$ wide-lane fazı için ofseti hesaplayın.

**11.2** Alıcı anteninin düzeltilmeyen yatay bir ofsetinin, kestirilen konumu uydulardan bağımsız olarak tam bu ofset kadar kaydırdığını gösterin.

**11.3** GPS'in en büyük nadir açısı 13.9°'dir. Aynı açıyı Galileo ($r^s=29\ 600$ km), yer sabit bir uydu (42 164 km) ve 800 km yükseklikteki bir uydunun üzerinde bulunan bir GPS alıcısı için hesaplayın. Anten kalibrasyonu için bundan ne çıkar?

**11.4** Yörünge öğlesindeki yaw hızını $\beta=0.5^\circ$, 3° ve 20° için hesaplayın (GPS). Dönme hızı en çok 0.11°/s olan bir uydu hangi $\lvert\beta\rvert$ değerinin altında geride kalır?

**11.5** Bir kuaterniyon $(0.9239, 0, 0, 0.3827)$ olsun. Bu hangi dönmedir? (11.12) matrisini hesaplayın ve $(1,0,0)$ vektörüne uygulayın. Gövde sistemi, yere bağlı sisteme göre aynı dönmeyle döndürülmüşse sabit bir vektörün $\mathbf v_{\text{body}}$ değeri nedir?

**11.6** Geometry-free kombinasyonda wind-up'ın $(\lambda_1-\lambda_2) \omega$ olduğunu ve Melbourne-Wübbena kombinasyonunda yok olduğunu gösterin. Wind-up unutulursa wide-lane ambiguity'de ne kadar hata oluşur?

**11.7** (11.21)'i türetin: doğrudan üçgenin maksimumuna göre early örneğini $e-d/2$, late örneğini $e+d/2$ noktasına koyun ve late örneğinin hâlâ yansıyan üçgenin maksimumundan önce olduğunu varsayın.

**11.8** (Bilgisayar) $\dot E=1.2\times10^{-4}$ rad/s ile 5°'den 85°'ye yükselen bir uyduyu $h=2$ m ve $a=0.3 e^{-E/20^\circ}$ için simüle edin. L1 ve L2'deki faz hatalarını ve ionosphere-free kombinasyonun hatasını hesaplayın. 5, 20 ve 60 dakikalık oturumlar için hatanın ortalamasını belirleyin. Nasıl azalıyor?

## Nerede kullanılıyor

* `pygnsslab.io.antex`: `Antex`, `Antenna.pco`, `Antenna.pcv` (çift doğrusal enterpolasyon, kalibrasyon eksikse yedek frekanslar), `CombinedAntex` (uydu antenleri ürünlerin sürümünden, alıcı antenleri en yeni dosyadan).
* `pygnsslab.models.satellite`: `nominal_attitude` (11.6, 11.7), `sun_elevation_beta`, `in_eclipse` (11.10), `nadir_angle` (11.5), `phase_windup` (11.15 ile 11.17 arası).
* `pygnsslab.io.orbex`: `Orbex.axes`, `quaternion_to_matrix` (uydu sisteminden yere bağlı sisteme geçiren $\mathbf M^\top$ matrisini verir), `nadir_misalignment` ($z$ ekseninin sınanması).
* `pygnsslab.positioning.ppp`: iki frekansın anten düzeltmeleri, ionosphere-free çarpanlarıyla birleştirilmiş; çevrim başına $c/(f_1+f_2)$ ile wind-up; varsayılan yükseklik açısı sınırı 7°.
* Basitleştirmeler: duruş dosyası yoksa nominal yaw steering, noon turn ve midnight turn sırasında bile ve bütün uydu tipleri için kullanılır; `exclude_eclipsed` istenirse gölgedeki uyduları çıkarır. Multipath modellenmez, yalnızca ağırlıklandırılır.

## Okuma önerileri

* [Rothacher ve Schmid (2010)][rothacher-schmid-2010]: ANTEX biçimi.
* [Montenbruck vd. (2015)][montenbruck-2015]: bütün GNSS uydularının geometrisi ve duruşu, gövde eksenlerinin tanımlarıyla.
* [Bar-Sever (1996)][bar-sever-1996], [Kouba (2009)][kouba-2009]: GPS uydularının öğle ve gece yarısındaki yaw duruşu. [Loyer vd. (2021)][loyer-2021]: duruş kuaterniyonlarının paylaşımı.
* [Wu vd. (1993)][wu-1993]: phase wind-up.
* [Petit ve Luzum (2010)][petit-luzum-2010], [Kouba (2015)][kouba-2015]: hassas konum belirleme bağlamında düzeltmeler.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: antenler ve multipath üzerine bölümleriyle el kitabı.

[bar-sever-1996]: appendix-e-bibliography.md#bar-sever-1996
[choi-2004]: appendix-e-bibliography.md#choi-2004
[genrich-bock-1992]: appendix-e-bibliography.md#genrich-bock-1992
[kouba-2009]: appendix-e-bibliography.md#kouba-2009
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[montenbruck-2015]: appendix-e-bibliography.md#montenbruck-2015
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[rothacher-schmid-2010]: appendix-e-bibliography.md#rothacher-schmid-2010
[schmid-2016]: appendix-e-bibliography.md#schmid-2016
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[van-dierendonck-1992]: appendix-e-bibliography.md#van-dierendonck-1992
[wanninger-2017]: appendix-e-bibliography.md#wanninger-2017
[wu-1993]: appendix-e-bibliography.md#wu-1993
[zhu-2003]: appendix-e-bibliography.md#zhu-2003
