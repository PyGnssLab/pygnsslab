# 13. Tek noktadan konum belirleme ve hız

Bir alıcı az önce açıldı. Elinde sekiz uydunun her birine ait birer pseudorange ve uyduların yayımladığı mesaj var.
Alıcı nerededir ve hangi hızla hareket etmektedir? Bu bölüm iki soruyu da eksiksiz yanıtlar; bunu, elli satırda
programlayabileceğiniz bir algoritmayla yapar. Önceki bölümlerin hazırladıklarını bir araya getirir: en küçük kareler
([4. bölüm](04-least-squares.md)), uydu yörüngeleri ve saatleri ([7. bölüm](07-orbits.md)), gözlem denklemleri
([8. bölüm](08-observation-equations.md)), troposferdeki ([9. bölüm](09-troposphere.md)) ve iyonosferdeki
([10. bölüm](10-ionosphere.md)) gecikmeler.

*Tek noktadan konum belirleme* (single point positioning, SPP) şu demektir: bir alıcı, bir epok, yalnızca kod ölçüleri ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 21. bölüm). Sonucun doğruluğu yaklaşık bir
metredir. Sonraki bölümlerdeki bütün hassas yöntemler buradan başlar.

## 13.1 Sorunun denklemlerle ifadesi

$s$ uydusunun $j$ frekansındaki pseudorange'i şöyledir:

```math
P^s_j = \rho^s + c\,dt_r - c\,dt^s + T^s + \mu_j I^s + b_{r,j} + b^s_j + \varepsilon . \tag{13.1}
```

Terimleri, haklarında ne bildiğimize göre sıralıyoruz.

| terim | büyüklük | ne yapıyoruz |
|---|---|---|
| $\rho^s$, uzaklık | 20 000 ile 26 000 km arası | alıcının bilinmeyen, uydunun bilinen konumunu içerir |
| $c dt_r$, alıcı saati | 300 km'ye (1 ms) kadar, daha fazla da olabilir | bilinmeyen, bütün uydular için aynı |
| $c dt^s$, uydu saati | 300 km'ye kadar | mesajdan bilinir |
| $T^s$, troposfer | zenitte 2.4 m, 10° yükseklik açısında 14 m kadar | model |
| $\mu_j I^s$, iyonosfer | birkaç metre ile onlarca metre arası | iki frekansın kombinasyonu ya da model |
| $b^s_j$, uydunun kod bias'ı | birkaç metreye kadar | mesajdaki grup gecikmesi |
| $b_{r,j}$, alıcının kod bias'ı | birkaç on metreye kadar | bir uydu sisteminin bütün uyduları için aynı: saatin parçası |
| $\varepsilon$, gürültü ve multipath | desimetrelerden metrelere | en küçük kareler |

Geriye dört bilinmeyen sayı kalır: üç koordinat ve alıcı saati. Bütün bilinmeyenlerin birimi aynı olsun diye bu bölümde saati metre cinsinden,
$c dt_r$ olarak sayıyoruz. Dört uyduyla dört bilinmeyeni çözebiliriz; daha fazlasıyla
denetleme ve ortalama alma olanağı doğar.

Alıcı saati artık alıcının kod bias'ını da içerir. Tek bir alıcıyla bu ikisini kimse birbirinden ayıramaz; konum için
de bunun önemi yoktur.

## 13.2 Doğrusallaştırma

Uzaklık, koordinatların doğrusal bir fonksiyonu değildir:

```math
\rho = \lVert \mathbf r^s - \mathbf r_r \rVert = \sqrt{(\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)} . \tag{13.2}
```

En küçük kareler doğrusal denklemler ister; bu yüzden, [4. bölümdeki](04-least-squares.md) gibi, yaklaşık bir $\mathbf r_0$ konumu
çevresinde doğrusallaştırıyoruz. (13.2)'nin karesini alıp iki tarafın alıcı konumuna göre türevini alıyoruz:

```math
\rho^2 = (\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)
\quad\Rightarrow\quad
2\rho\, d\rho = -2\,(\mathbf r^s-\mathbf r_r)\cdot d\mathbf r_r
\quad\Rightarrow\quad
d\rho = -\mathbf u\cdot d\mathbf r_r ,\qquad \mathbf u=\frac{\mathbf r^s-\mathbf r_r}{\rho}. \tag{13.3}
```

Bunun basit bir anlamı vardır. Bir uyduya doğru bir metre yürürsem uzaklık bir metre kısalır. Uydunun doğrultusuna dik
yürürsem uzaklık değişmez. Bu iki durumun arasında, açının kosinüsü
belirleyicidir.

Yaklaşık $\mathbf r_0$ konumu ve yaklaşık bir saatle hesapladığımız pseudorange $P^s_0$ olsun
(nasıl hesaplandığını 13.3 kısmı gösterir). *Ölçülen eksi hesaplanan* (observed minus computed) değer $y^s = P^s-P^s_0$'dır ve doğrusal modeli şöyledir:

```math
y^s = -\mathbf u^s\cdot\delta\mathbf r + \delta(c\,dt_r) + \varepsilon^s . \tag{13.4}
```

$n$ uydu için denklemleri $\mathbf y=\mathbf A \mathbf x+\boldsymbol\varepsilon$ biçiminde topluyoruz; burada

```math
\mathbf A=\begin{pmatrix}
-u^1_x & -u^1_y & -u^1_z & 1\\
-u^2_x & -u^2_y & -u^2_z & 1\\
\vdots & \vdots & \vdots & \vdots\\
-u^n_x & -u^n_y & -u^n_z & 1
\end{pmatrix},\qquad
\mathbf x=\begin{pmatrix}\delta x\\ \delta y\\ \delta z\\ \delta(c\,dt_r)\end{pmatrix}, \tag{13.5}
```

olur. Çözüm de şöyledir:

```math
\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\,\mathbf y,\qquad
\mathbf Q_{\hat x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}. \tag{13.6}
```

$\hat{\mathbf x}$'i yaklaşık değerlere ekliyor, her şeyi daha iyi olan bu konumla yeniden hesaplıyor ve hiçbir şey
değişmeyene kadar tekrarlıyoruz. Bu, [4. bölümdeki](04-least-squares.md) Gauss-Newton iterasyonudur.

**Yaklaşık konum ne kadar iyi olmalıdır?** Doğrusal model ikinci dereceden terimi ihmal eder. Bir $\delta$ adımı için uzaklık, bu terimle birlikte şöyledir:

```math
\rho(\mathbf r_0+\boldsymbol\delta)=\rho_0-\mathbf u\cdot\boldsymbol\delta+\frac{\delta_\perp^2}{2\rho_0}+\dots , \tag{13.7}
```

Burada $\delta_\perp$, adımın $\mathbf u$'ya dik olan kısmıdır. Uydular 20 000 km ve daha uzakta olduğu için bu
terim büyük adımlarda bile küçüktür. *Dünya'nın merkezinden* başlayın; bu, 6371 km'lik bir hatadır. O zaman bütün uydular 26 600 km uzaktadır. Bir sonraki hata
$6371^2/(2\cdot 26600)\approx 760$ km mertebesindedir, ondan sonraki $760^2/(2\cdot22000)\approx 13$ km, sonraki birkaç metre, daha sonraki ise
milimetreden çok daha küçüktür. (Uyduların geometrisi bu sayıları büyütür; bunu 13.5 kısmı açıklar.) Uygun birimlerle bakıldığında her iterasyon
hatanın karesini alır. Beş iterasyon bizi hiçbir şey bilmediğimiz bir durumdan sonuca götürür; demek ki yaklaşık bir konuma ihtiyaç yoktur.

Bunu benzetimle ürettiğimiz uydularla sınıyoruz: GPS'teki gibi altı yörünge düzleminde 24 uydu.

```python
import numpy as np

C, OMEGA = 299792458.0, 7.2921151467e-5

def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    """Earth-fixed positions (n, 3) [m] of satellites in circular orbits at time t [s]."""
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - OMEGA * t
    u = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(u) - np.sin(node) * np.sin(u) * np.cos(inc),
                                np.sin(node) * np.cos(u) + np.cos(node) * np.sin(u) * np.cos(inc),
                                np.sin(u) * np.sin(inc)])

def station(lat, lon, h):
    """Earth-fixed position [m] and the rotation matrix to east, north, up."""
    e2, sl, cl, so, co = 6.69437999014e-3, np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    n = 6378137.0 / np.sqrt(1 - e2 * sl**2)
    xyz = np.array([(n + h) * cl * co, (n + h) * cl * so, (n * (1 - e2) + h) * sl])
    return xyz, np.array([[-so, co, 0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])

truth, enu = station(np.radians(47.0), np.radians(8.0), 500.0)
sat = satellites(3600.0)
up = (sat - truth) @ enu[2] / np.linalg.norm(sat - truth, axis=1)          # sine of the elevation
sat = sat[up > np.sin(np.radians(10.0))]
P = np.linalg.norm(sat - truth, axis=1) + C * 0.2e-3                      # the receiver clock is 0.2 ms ahead

r, clock = np.zeros(3), 0.0                                              # start at the centre of the Earth
print(len(sat), "satellites\n iteration    step [m]    error of the position [m]   clock [m]")
for k in range(1, 7):
    d = sat - r
    rho = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / rho[:, None], np.ones(len(sat))])
    x = np.linalg.solve(A.T @ A, A.T @ (P - rho - clock))
    r, clock = r + x[:3], clock + x[3]
    print(f"{k:6d} {np.linalg.norm(x[:3]):15.4f} {np.linalg.norm(r - truth):18.6f} {clock:18.4f}")
```

```text
6 satellites
 iteration    step [m]    error of the position [m]   clock [m]
     1    7722247.2057     1355727.734321       1462003.9530
     2    1305452.2757       50398.125359        115160.6829
     3      50321.9213          76.311192         60039.3831
     4         76.3110           0.000179         59958.4918
     5          0.0002           0.000000         59958.4916
     6          0.0000           0.000000         59958.4916
```

Sayılar (13.7)'nin öngördüğü gibi davranıyor. Yazılım da aynı iterasyonu kullanır ve adım
0.1 mm'den küçük olunca durur.

## 13.3 Hesaplanan pseudorange, adım adım

"Ölçülen eksi hesaplanan" sözü, işin büyük kısmını gizler. $P^s_0$'ı elde etmek için her uyduda aşağıdaki listeyi baştan sona uygularız.

**1. Gönderilme anı.** Uydunun, sinyal ondan ayrıldığı andaki konumu gerekir; bu an, alınma anından yaklaşık 0.07 s
öncedir. İlk bakışta zor görünür: alıcı saatinin hatası bilinmemektedir ve bir uydu 1 ms'de 4 m
yol alır. Ama sorunu pseudorange'in kendisi çözer. Tanımı gereği ([6. bölüm](06-signals.md)) pseudorange, alıcı saatinin
alınma anında gösterdiği değer ile uydu saatinin gönderilme anında gösterdiği değer arasındaki farkın $c$ katıdır:

```math
P = c\,\bigl(t_r^{\text{saat}} - t_{\text{sat}}^{\text{saat}}\bigr)
\quad\Rightarrow\quad
t_{\text{sat}}^{\text{saat}} = t_r^{\text{saat}}-\frac{P}{c} . \tag{13.8}
```

Ölçünün zaman etiketi, alıcı saatinin gösterdiği değerin *ta kendisidir*. Alıcı saatinin hatası hem etikette hem de
$P$'de vardır ve fark alınınca yok olur. Uydu saatinin gösterdiği değer ise gerçek zamandan yalnızca bilinen
$dt^s$ hatası kadar farklıdır; buna göre:

```math
t_{\text{em}} = t_r^{\text{saat}} - \frac{P}{c} - dt^s . \tag{13.9}
```

$dt^s$'yi önce düzeltilmemiş zamanla, sonra bir kez daha hesaplıyoruz. Uydu saati saniyede
$10^{-10}$ s'den az değiştiği için bir tekrar yeterlidir.

**2. Uydunun konumu ve saati**, $t_{\text{em}}$ anında, yayın efemerisinden ([7. bölüm](07-orbits.md)). Saat,
periyodik görelilik terimini de içerir ([IS-GPS-200][is-gps-200]).

**3. Grup gecikmesi.** Yayımlanan saat, belirli bir sinyal kombinasyonuna göre verilir; GPS'te bu, L1 ve L2'nin ionosphere-free
kombinasyonudur. Bu kombinasyon için düzeltme gerekmez. Yalnızca L1 kullanan ise mesajdaki
$T_{GD}$ grup gecikmesini saatten çıkarmalıdır ([IS-GPS-200][is-gps-200]):

```math
dt^s_{L1} = dt^s - T_{GD},\qquad dt^s_{Lj} = dt^s-\mu_j\,T_{GD}. \tag{13.10}
```

$\mu_j$ çarpanı iyonosfer gecikmesindekiyle aynıdır, çünkü $T_{GD}$, düzeltmelerin ionosphere-free
kombinasyonu sıfır olacak biçimde tanımlanmıştır. Tipik değerler birkaç nanosaniyedir ve yaklaşık 20 ns'ye, yani 6 m'ye kadar çıkar. [7. bölümdeki](07-orbits.md) hassas saatler de
bir ionosphere-free kombinasyona göre verilir. Bunlarla ve tek frekansla çalışılırken $T_{GD}$'nin yerini, uyduların yayımlanmış kod bias'ları ([8. bölüm](08-observation-equations.md)) alır.

**4. Dünya'nın dönmesi.** Koordinatlarımız Dünya'ya bağlıdır ve gönderilme anındaki eksenler, alınma anındakilerle aynı değildir.
Yolculuk süresi $\tau=\rho/c$ boyunca Dünya $\omega\tau$ kadar döner. Uydunun konumunu $z$ ekseni etrafında bu açı kadar
döndürüyoruz ([3. bölüm](03-coordinates.md) ve [8. bölüm](08-observation-equations.md)). Bu adım atlanırsa uzaklık
yaklaşık 40 m'ye kadar hatalı olur. Konum da doğuya doğru ekvatorda 35 m, 47° enleminde 24 m, 70°'de 12 m hatalı çıkar.

**5. Uzaklık ve doğrultu**, $\rho$ ve $\mathbf u$; bunlardan da yükseklik açısı ve azimut. *Yükseklik açısı sınırının* (elevation mask;
varsayılan 10°) altındaki uydular dışarıda bırakılır. Bu ancak ikinci iterasyondan itibaren, elde makul bir konum varken yapılabilir.

**6. Troposfer.** Hava verisi yoksa zenit gecikmesini standart bir atmosfer ve [Saastamoinen (1972)][saastamoinen-1972] formülleri,
eğik gecikmeyi de basit bir mapping fonksiyonu verir ([9. bölüm](09-troposphere.md)). Alçak yükseklik açılarında birkaç desimetrelik hata
kalır.

**7. İyonosfer**, tek frekansla çalışıyorsak (13.7 kısmı).

**8. Toplam:**

```math
P_0 = \rho_0 + (c\,dt_r)_0 - c\,dt^s + T + \mu_j I . \tag{13.11}
```

İlke olarak 4 ile 8 arasındaki adımlar alıcının konumuna bağlıdır ve her iterasyonda tekrarlanır. 1 ile 3 arasındaki adımlar ise bağlı değildir.

## 13.4 Ağırlıklar

Pseudorange'lerin hepsi aynı ölçüde iyi değildir. Alçaktaki bir uydunun sinyali atmosferde daha uzun yol alır ve atmosfer modelleri kusursuz değildir.
Anten bu sinyali daha düşük kazançla alır, çevreden gelen yansımalar da daha güçlüdür. Bunun yaygın ve basit ifadesi şudur ([Dach vd., 2015][dach-2015], 7.4.3 kısmı):

```math
\sigma(E)=\frac{\sigma_0}{\sin E},\qquad w=\frac1{\sigma^2(E)} . \tag{13.12}
```

Standart sapma 30°'de zenittekinin iki katı, 10°'de ise neredeyse altı katıdır. Standart sapmanın ters karesi olan ağırlık 10°'de,
zenitteki ağırlığın yalnızca %3'üdür.

İki frekansın kombinasyonu $\sigma_0$'ı değiştirir. $\alpha=f_1^2/(f_1^2-f_2^2)$ ve $\beta=-f_2^2/(f_1^2-f_2^2)$ ile
ionosphere-free kod $P_{IF}=\alpha P_1+\beta P_2$'dir ve varyansların yayılmasından şu çıkar:

```math
\sigma_{IF}=\sqrt{\alpha^2+\beta^2}\;\sigma_0 = 2.98\,\sigma_0\quad\text{(GPS L1 ve L2)}. \tag{13.13}
```

Bazı uydularda iki, bazılarında tek frekans varsa ağırlıkları bu çarpanı yansıtmalıdır.

$\sigma_0$'ın gerçekçi olup olmadığını, dengelemeden sonra residual'lar gösterir. [4. bölümdeki](04-least-squares.md)
$\hat\sigma_0^2=\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}/(n-u)$ varyans faktörü ($u$ bilinmeyen sayısıdır) 1'e yakın olmalıdır. Sekiz
uyduyla redundancy (fazla ölçü sayısı) 4'tür ve dört değerden kestirilen bir varyansın kendisi de %70 belirsizdir ($\sqrt{2/4}$). Küçük
bir değer rastlantı olabilir. Bu yüzden yazılım, $\hat\sigma_0^2>1$ olduğunda kovaryansı büyütür, ama hiçbir zaman küçültmez.

## 13.5 Dilution of precision

### Tanım

Hiçbir şey ölçmeden önce, uyduların geometrisinin uzaklık hatalarını konum hatalarına nasıl
dönüştürdüğünü hesaplayabiliriz. Bütün uzaklıkların standart sapması aynı $\sigma$ olsun. O zaman $\mathbf W=\mathbf I/\sigma^2$'dir ve şunu elde ederiz:

```math
\mathbf Q_{\hat x}=\sigma^2\,\mathbf G,\qquad \mathbf G=(\mathbf A^\top\mathbf A)^{-1}. \tag{13.14}
```

$\mathbf G$'nin içinde doğrultulardan başka bir şey yoktur. Konum kısmını, [3. bölümdeki](03-coordinates.md) matrisle
doğu, kuzey ve yukarıya döndürüyoruz. Bu, $\mathbf A$'yı yerel sistemdeki doğrultularla yazmakla aynıdır:

```math
-\mathbf u^s \;\to\; \bigl(-\cos E\sin\alpha,\;-\cos E\cos\alpha,\;-\sin E\bigr). \tag{13.15}
```

Köşegen elemanların toplamlarının karekökleri *dilution of precision* (DOP) değerleridir ([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 11. bölüm):

```math
\begin{aligned}
\text{HDOP}&=\sqrt{G_{EE}+G_{NN}}, & \text{VDOP}&=\sqrt{G_{UU}}, & \text{TDOP}&=\sqrt{G_{tt}},\\
\text{PDOP}&=\sqrt{G_{EE}+G_{NN}+G_{UU}}, & \text{GDOP}&=\sqrt{G_{EE}+G_{NN}+G_{UU}+G_{tt}} .
\end{aligned} \tag{13.16}
```

PDOP eksenlere bağlı değildir: bir matrisi döndürdüğümüzde izi değişmez,
$\mathrm{tr}(\mathbf R\mathbf G\mathbf R^\top)=\mathrm{tr}(\mathbf G)$.

Uygulamada kural şudur:

```math
\sigma_{\text{yatay}}=\text{HDOP}\cdot\sigma,\qquad \sigma_{\text{yükseklik}}=\text{VDOP}\cdot\sigma . \tag{13.17}
```

1 m'lik uzaklık hatası ve 1.2'lik HDOP, yatay konumda 1.2 m verir. Açık gökyüzü altında PDOP'un 3'ün altında olması
normaldir. Yazılım, PDOP'u 20'nin üstünde olan epokları çözmez.

### İyi ve kötü geometri

![İki uydu çifti: doğrultular birbirine dikse konumun belirsizliği küçüktür, doğrultular birbirine yakınsa uzun ve dardır](figures/ch13-geometry.svg)

*Saati bilinen düz bir dünya. Her uydu, alıcının içinde bulunması gereken bir şerit verir; şeridin genişliği uzaklığın
belirsizliğidir. Solda: şeritler dik kesişir ve ortak bölgeleri küçüktür. Sağda: uydular birbirine yakındır ve
uzaklıklar önceki kadar iyi olduğu halde bölge uzundur.*

İyi geometri, $\mathbf u$ doğrultularının her yana dağılması demektir. En kötü durumda bütün birim
vektörlerin uçları tek bir düzlemdedir, örneğin bütün uydular aynı yükseklik açısındadır. O zaman yükseklik sütunu $-\sin E$, saat
sütunu $1$'in bir katı olur ve $\mathbf A^\top\mathbf A$'nın tersi yoktur. Artık kimse daha yüksek bir konumu farklı bir saat değerinden ayırt edemez.

### Yükseklik neden daha kötüdür

GNSS'te yükseklikler, yatay koordinatlardan yaklaşık iki kat daha belirsizdir. Neden olarak çoğu zaman bütün uyduların üstümüzde
olduğu, altımızda hiç uydu bulunmadığı söylenir. Bu doğrudur, ama bu etki ancak saat de bilinmeyen olduğu için ortaya çıkar. Bunu bir formülle görebiliriz.

$n$ uydunun bütün azimutlara eşit dağıldığını varsayalım. O zaman doğu ve kuzey sütunları ne birbirleriyle
ne de yükseklik ve saatle korelasyonludur, çünkü $\sum\sin\alpha=\sum\cos\alpha=\sum\sin\alpha\cos\alpha=0$'dır. Doğu için yalnızca kendi sütunu önemlidir:

```math
G_{EE}=\frac1{\sum\cos^2E\,\sin^2\alpha}=\frac{2}{n\,\overline{\cos^2E}} . \tag{13.18}
```

Üst çizgi uydular üzerinden ortalamayı gösterir; $\sin^2\alpha$'nın ortalaması $\tfrac12$'dir. Yükseklik ve saat için sütunları $-\sin E$ ve $1$ olan
$2\times2$'lik bir sistem elde ederiz:

```math
\mathbf N=n\begin{pmatrix}\overline{\sin^2E} & -\overline{\sin E}\\ -\overline{\sin E} & 1\end{pmatrix},\qquad
G_{UU}=(\mathbf N^{-1})_{11}=\frac{1}{n\,\bigl(\overline{\sin^2E}-\overline{\sin E}^{\,2}\bigr)}=\frac1{n\,\mathrm{var}(\sin E)} . \tag{13.19}
```

İşin anahtarı budur: saat bilinmiyorsa yüksekliği belirleyen, $\sin E$'nin kendisi değil, $\sin E$'nin uydudan uyduya *değişimidir*.

Şimdi uydular, görünen gökyüzünü bir $E_0$ sınırının üstünde eşit yoğunlukta kaplasın. Küre üzerinde eşit alanlar $\sin E$'nin eşit
aralıklarına karşılık gelir; bu yüzden $\sin E$, $s_0=\sin E_0$ ile 1 arasında düzgün dağılmıştır. Genişliği $1-s_0$ olan düzgün dağılımın varyansı $(1-s_0)^2/12$,
$\sin^2E$'nin ortalaması ise $(1+s_0+s_0^2)/3$'tür. Sınır ufukta olursa, $s_0=0$, şunları buluruz:

```math
G_{EE}=\frac{2}{n\cdot\frac23}=\frac3n,\qquad G_{UU}=\frac{12}{n} . \tag{13.20}
```

Yükseklik tam olarak $\sqrt{12/3}=2$ kat daha kötüdür. Şimdi iki düşünce deneyi yapalım:

* **Saat biliniyor.** O zaman $G_{UU}=1/(n \overline{\sin^2E})=3/n$ olur, doğununkiyle aynı. Saat biliniyorsa uyduların yalnızca bir yanda
  bulunması bir dezavantaj değildir.
* **Dünya saydam** ve altımızdaki uydular da kullanılabiliyor. O zaman $\sin E$, $-1$ ile 1 arasına dağılır, varyansı $1/3$'tür ve
  $G_{UU}=3/n$ olur, yine eşit.

Demek ki yüksekliği kötüleştiren, gökyüzünün tek yanlı olması ile bilinmeyen saatin *birleşimidir*. Bütün uydulara uzaklığın daha büyük çıkması
"saat ileri" ya da "istasyon daha alçakta" anlamına gelebilir; bu ikisini yalnızca yüksek ve alçak uydular arasındaki farklar ayırır. Bu, ölçüleri kötü olduğu halde alçak uyduların
yükseklik için neden değerli olduğunu da açıklar. 10°'lik bir sınırla oran 2.3 olur, 30° ile 3.2'dir.

```python
def sky(n, mask, rng):
    """Directions spread evenly over the sky above the mask: east, north, up components."""
    s, az = rng.uniform(np.sin(mask), 1.0, n), rng.uniform(0, 2 * np.pi, n)
    return np.column_stack([np.sqrt(1 - s**2) * np.sin(az), np.sqrt(1 - s**2) * np.cos(az), s])

rng = np.random.default_rng(1)
print("mask   sqrt(n G_EE): formula, random   sqrt(n G_UU): formula, random   ratio")
for mask in np.radians([0.0, 10.0, 30.0]):
    n, s0 = 200000, np.sin(mask)
    A = np.column_stack([-sky(n, mask, rng), np.ones(n)])
    G = np.linalg.inv(A.T @ A)
    east = np.sqrt(2 / (1 - (1 + s0 + s0**2) / 3))
    height = np.sqrt(12) / (1 - s0)
    print(f"{np.degrees(mask):4.0f}{east:15.3f}{np.sqrt(n * G[0, 0]):9.3f}{height:22.3f}{np.sqrt(n * G[2, 2]):9.3f}{height / east:13.2f}")
```

```text
mask   sqrt(n G_EE): formula, random   sqrt(n G_UU): formula, random   ratio
   0          1.732    1.730                 3.464    3.467         2.00
  10          1.828    1.830                 4.192    4.191         2.29
  30          2.191    2.192                 6.928    6.931         3.16
```

Formüller daha çok uydunun değerini de gösterir: her DOP $1/\sqrt n$ ile küçülür. Bir uydu sistemi yerine
dördü kullanılınca uydu sayısı dört katına çıkar, DOP ise yaklaşık yarıya iner.

### Planlama

Yörüngeler günler öncesinden bilinir; bu yüzden DOP araziye çıkmadan hesaplanabilir: konumlar bir almanaktan alınır, ölçü yeri için doğrultular hesaplanır,
binaların ya da ağaçların arkasında kalan uydular çıkarılır, sonra (13.16) uygulanır. Birden çok uydu sistemi varken açık gökyüzü altında buna pek gerek kalmaz. Bir sokakta ya da bir duvarın dibinde ise hâlâ gerekir.

```python
sid = 86164.0                                             # one sidereal day: the geometry repeats
def dops(sat, xyz, enu, mask):
    d = (sat - xyz) @ enu.T
    u = d / np.linalg.norm(d, axis=1)[:, None]
    u = u[u[:, 2] > np.sin(mask)]
    if len(u) < 4:
        return np.array([len(u), np.nan, np.nan, np.nan])
    G = np.linalg.inv(np.column_stack([-u, np.ones(len(u))]).T @ np.column_stack([-u, np.ones(len(u))]))
    return np.array([len(u), np.sqrt(G[0, 0] + G[1, 1]), np.sqrt(G[2, 2]), np.sqrt(np.trace(G[:3, :3]))])

print("mask   satellites   HDOP   VDOP   PDOP   PDOP > 6, share of the day")
for mask in (5.0, 10.0, 20.0, 30.0):
    day = np.array([dops(satellites(t), truth, enu, np.radians(mask)) for t in np.arange(0, sid, 300)])
    med = np.nanmedian(day, axis=0)
    bad = np.mean(~(day[:, 3] <= 6))
    print(f"{mask:3.0f}{med[0]:11.0f}{med[1]:10.2f}{med[2]:7.2f}{med[3]:7.2f}{100 * bad:12.0f} %")
```

```text
mask   satellites   HDOP   VDOP   PDOP   PDOP > 6, share of the day
  5          8      1.04   1.38   1.73           0 %
 10          7      1.10   1.67   2.01           0 %
 20          5      1.58   2.58   3.02          22 %
 30          4      2.70   5.93   6.75          64 %
```

![24 uydunun 47 derece kuzey enleminde bir gün boyunca gökyüzü çizimi ve iki yükseklik açısı sınırı için gün içindeki PDOP](figures/ch13-sky-dop.svg)

*Benzetimle üretilmiş 24 uyduluk bir sistem, 47° kuzey enleminden görünüşü. Solda: uyduların bir gün boyunca izlediği yollar; merkez zenit, en dıştaki
çember ufuktur. Kuzeydeki boşluğun nedeni, yörüngelerin yalnızca 55° coğrafi enleme kadar ulaşmasıdır: hiçbir GPS uydusu
kutbun üzerinden geçmez. Sağda: gün içinde PDOP (12'nin üstündeki değerler çizilmemiştir).*

24 uydu ve 30°'lik bir sınırla çoğu zaman yalnızca dört uydu görünür ve günün üçte ikisinde çözüm kötüdür ya da olanaksızdır. Sistemlerde gereken en az sayıdan
fazla uydu bulunmasının ve alıcıların sistemleri birleştirmesinin nedenlerinden biri budur.

## 13.6 Birden fazla uydu sistemi

GPS, Galileo, GLONASS ve BeiDou'nun her biri kendi sistem zamanını kullanır; alıcı da onların sinyallerini farklı miktarlarda geciktirir. Hepsi için tek bir saat
bilinmeyeni alınsaydı bu farklar konuma yüklenirdi. Çaresi, her uydu sistemi için ayrı bir saat bilinmeyenidir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 21. bölüm). GPS ve Galileo ile
tasarım matrisi şöyle olur:

```math
\mathbf A=\begin{pmatrix}
-\mathbf u^{G\top} & 1 & 0\\
-\mathbf u^{E\top} & 0 & 1
\end{pmatrix}
\quad\text{burada}\quad
\mathbf x=\bigl(\delta\mathbf r,\ c\,dt_{r}^G,\ c\,dt_{r}^E\bigr). \tag{13.21}
```

Başka bir yazılışta bir saat ve bir *sistemler arası bias* (inter-system bias, ISB) vardır: $c dt_r^E=c dt_r^G+\text{ISB}^E$. Sütunlar GPS satırlarında $(1,0)$,
Galileo satırlarında $(1,1)$ olur. İkisi aynı modeldir: ikinci bilinmeyen takımı, birincinin tersi alınabilen doğrusal bir fonksiyonudur. Konum ve residual'lar
tıpatıp aynıdır. Tek bir epokta seçim zevk meselesidir. Bir filtrede ise ikinci biçim daha iyidir, çünkü sistemler arası bias neredeyse hiç değişmez ve
epoktan epoka taşınabilir; saat ise taşınamaz ([15. bölüm](15-precise-point-positioning.md)).

Bunun bedeli nedir? Her uydu sisteminin bir uydusu kendi saatine harcanır. $k$ sistemle $3+k$ uydu gerekir. Eklenen bir sistemin tek bir
uydusu hiçbir şey kazandırmaz: bir denklemi vardır, bir de bilinmeyen getirir.

## 13.7 İyonosfer için ne yapmalı

Dört seçenek vardır.

| yöntem | gürültü çarpanı | sistematik hata | ne zaman |
|---|---:|---|---|
| ionosphere-free kombinasyon | 2.98 (L1/L2), 2.59 (L1/L5) | yaklaşık bir santimetreye kadar | iki frekans |
| yayın modeli (Klobuchar) | 1 | gecikmenin yaklaşık yarısı kalır, gündüz metrelerce | tek frekans, gerçek zamanlı |
| global harita (IONEX) | 1 | birkaç desimetre ile bir metre arası ([Øvstedal, 2002][ovstedal-2002]) | tek frekans, sonradan |
| hiçbiri | 1 | gecikmenin tamamı | yalnızca sınama için |

Yayın modeli, gecikmenin yaklaşık yarısını gidermek üzere tasarlanmıştır ([Klobuchar, 1987][klobuchar-1987]). Seçim, gürültü ile bias arasında bir ödünleşmedir. Gecikmenin küçük olduğu
gece saatlerinde tek frekanslı konumun saçılması ionosphere-free olanınkinden küçük olabilir; bunu gerçek veride göreceğiz. Gündüz
ve Güneş'in etkin olduğu yıllarda ise ionosphere-free kombinasyon çok daha iyidir.

Modellenmemiş bir iyonosfer konumu nasıl etkiler? Bütün uzaklıklar fazla uzundur, en çok da alçak uydularınkiler. Ortak kısmı saat üstlenir.
Geriye kalan etki, alçak uydular yüksektekilere göre daha uzaktaymış izlenimini verir; olduğundan *daha yüksekte* duran bir alıcı da tam bunu görürdü. Bu nedenle düzeltilmemiş iyonosfer (ya da
troposfer) fazla büyük yükseklikler verir, yatay konum ise bundan daha az zarar görür.

Yazılım seçimi kendisi yapar: alıcıda varsa iki frekans, yoksa yayın modeli. Navigasyon dosyasında modelin sekiz katsayısı yoksa hiçbir düzeltme yapılmaz ve bir uyarı bunu söyler.

## 13.8 Kötü bir ölçüyü bulmak

Yansımış bir sinyal ya da saati yanlış bir uydu, bir uzaklığı onlarca metre bozabilir. En küçük kareler böyle bir hatayı konuma ve bütün
residual'lara yayar. En basit test şudur:

1. $\hat{\mathbf v}$ residual'ları, iterasyon yakınsadıktan sonra hesaplanır;
2. $\lvert\hat v\rvert/\sigma(E)$ değeri en büyük olan uydu seçilir;
3. bu değer 5'ten ve $\lvert\hat v\rvert$ 8 m'den büyükse uydu çıkarılır ve baştan başlanır.

Her seferinde tek bir uydu çıkarılır, çünkü kötü bir uzaklık birden çok residual'ı büyütür. İki sınır vardır, çünkü zenitteki bir uydunun
$\sigma$'sı küçüktür ve pek zararı olmayan 3 m'lik bir sapma yüzünden kaybedilmemelidir.

Test redundancy ister. Dört uydu ve dört bilinmeyenle, hatalar ne olursa olsun bütün residual'lar sıfırdır. Beş uyduyla bir şeylerin yanlış olduğu görülebilir, ama
hangi uydunun hatalı olduğu anlaşılmaz: residual vektörünün yalnızca bir serbestlik derecesi vardır ve doğrultusunu geometri belirler. Altı uydudan itibaren kötü olan tek bir uydu
bulunabilir. Bu düşünce *receiver autonomous integrity monitoring* (RAIM, alıcının kendi başına bütünlük denetimi) adıyla bilinir ([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 11. bölüm). [14. bölüm](14-data-quality.md)
testleri, her ölçünün redundancy'sini hesaba katarak genel biçimde ele alır.

```python
def solve(P, sat, r0, sigma):
    r, clock = r0.copy(), 0.0
    for _ in range(8):
        d = sat - r
        rho = np.linalg.norm(d, axis=1)
        A = np.column_stack([-d / rho[:, None], np.ones(len(sat))])
        W = np.diag(1 / sigma**2)
        x = np.linalg.solve(A.T @ W @ A, A.T @ W @ (P - rho - clock))
        r, clock = r + x[:3], clock + x[3]
    return r, P - np.linalg.norm(sat - r, axis=1) - clock

rng = np.random.default_rng(3)
el = np.arcsin((sat - truth) @ enu[2] / np.linalg.norm(sat - truth, axis=1))
sigma = 0.5 / np.sin(el)
noisy = P + sigma * rng.standard_normal(len(sat))
noisy[2] += 60.0                                                       # a bad range
use = np.arange(len(sat))
for step in range(2):
    pos, v = solve(noisy[use], sat[use], truth + 1e4, sigma[use])
    e, n, u = enu @ (pos - truth)
    print(f"{len(use)} satellites: error E {e:6.1f} N {n:6.1f} U {u:6.1f} m; residuals", np.round(v, 1))
    worst = np.argmax(np.abs(v) / sigma[use])
    use = np.delete(use, worst)
    print("  largest normalised residual: satellite", worst, f"({np.abs(v[worst]) / sigma[worst]:.0f} sigma)")
```

```text
6 satellites: error E   18.0 N   16.7 U   42.2 m; residuals [-10.   -2.3  26.4 -11.2 -22.9  10.3]
  largest normalised residual: satellite 2 (30 sigma)
5 satellites: error E    0.8 N    1.7 U   -4.2 m; residuals [-0.1 -0.4  0.   0.6  0.1]
  largest normalised residual: satellite 3 (1 sigma)
```

Kötü uydunun residual'ı, eklenen 60 m'den çok daha küçüktür, çünkü konum hataya doğru kaymıştır. Yine de göze çarpar. İkinci
turda hiçbir residual 5 sigma'nın üstünde değildir ve çözüm, kalan uydularla kabul edilir.

### Residual'ı en büyük olan uydu her zaman kötü olan değildir

Yukarıdaki test bir residual'ı *ölçünün* standart sapmasıyla karşılaştırır. 4.14 kısmı buna karşı uyarır: residual'ın kendi standart sapması vardır, $\sigma_i\sqrt{r_i}$; $r_i$, (4.17)'deki redundancy sayısıdır. Altı uydu ve dört bilinmeyenle altı $r_i$ sayısının toplamı 2'dir, yani birçoğu küçüktür. Bir
$\nabla$ hatası o zaman kendi residual'ında yalnızca $r_i\nabla$ bırakır. Gerisi konumu kaydırır ve oradan *öteki* uyduların residual'larına geçer. *Standartlaştırılmış residual* $w_i=\hat v_i/(\sigma_i\sqrt{r_i})$, (4.42), bu zayıflığı taşımaz: $w_i^2$, $i$ uydusu dışarıda bırakılınca bütün
$(\hat v/\sigma)^2$ değerlerinin toplamının tam olarak ne kadar azaldığını verir. $\hat v_i/r_i$ ise hatanın kendisinin bir kestirimidir. Altı uydunun her birini sırayla 60 m hatalı yapalım:

```python
def standardised(v, sat, r, sigma):
    """Standardised residuals (4.42), estimated errors, redundancy numbers (4.17)."""
    d = sat - r
    A = np.column_stack([-d / np.linalg.norm(d, axis=1)[:, None], np.ones(len(sat))])
    W = np.diag(1 / sigma**2)
    share = 1 - np.diag(A @ np.linalg.solve(A.T @ W @ A, A.T @ W))
    return np.abs(v) / (sigma * np.sqrt(share)), np.abs(v) / share, share

noisy[2] -= 60.0                                                       # all ranges are good again
print("bad satellite  redundancy   largest |v|/sigma   largest w   estimated error   w^2 minus that of the second")
for bad in range(6):
    wrong = noisy.copy()
    wrong[bad] += 60.0
    pos, v = solve(wrong, sat, truth + 1e4, sigma)
    w, size, share = standardised(v, sat, pos, sigma)
    first, second = np.argsort(-w)[:2]
    print(f"{bad:13d} {share[bad]:11.2f} {np.argmax(np.abs(v) / sigma):19d} {first:11d} {size[first]:15.0f} m {w[first]**2 - w[second]**2:22.1f}")
```

```text
bad satellite  redundancy   largest |v|/sigma   largest w   estimated error   w^2 minus that of the second
            0        0.23                   2           0              60 m                    0.1
            1        0.40                   1           1              59 m                  345.2
            2        0.44                   2           2              60 m                   94.0
            3        0.14                   2           3              60 m                   50.8
            4        0.54                   4           4              61 m                  261.1
            5        0.25                   2           5              60 m                    0.1
```

Basit test altı uydudan üçünü buluyor. Öteki durumlarda iyi bir uyduyu çıkarıp kötü olanı bırakırdı. Standartlaştırılmış residual altısını da buluyor ve kestirilen hata bir iki metre içinde doğru çıkıyor.

Son sütun bir uyarıdır. 0 ve 5 numaralı uydularda en iyi açıklamanın $w_i^2$ değeri, ikinci en iyininkinden yalnızca biraz büyük. Gürültü biraz farklı olsaydı sıra değişirdi. *Beş* uyduyla durum hep böyledir: residual'ların yalnızca bir serbestlik derecesi olduğu için bütün $\lvert w_i\rvert$ değerleri eşittir. Bir
şeyin yanlış olduğu görülür, ama neyin yanlış olduğunu hiçbir şey söyleyemez. O zaman hiçbir uyduyu çıkarmamak, yanlış olanı çıkarmaktan iyidir.

Yazılım bu büyüklüklerle çalışır. $w_i$ değeri en büyük olan uydu, $w_i$ 5'ten ve *kestirilen hata* 8 m'den büyükse çıkarılır. Tek bir istisna vardır: başka bir uydu uyumsuzluğu aynı derecede iyi açıklıyorsa ($w^2$ farkı 1'den küçükse) ve birini çıkarınca bulunan konum, ötekini çıkarınca bulunandan
1 m'den fazla ayrılıyorsa. O zaman hangi konumun doğru olduğunu kimse bilemez. Bütün uydular kalır, konumun standart sapması residual'larla birlikte büyür ve `extra["unresolved_outlier"]` o epoku işaretler. Kendi saati olan bir uydu sisteminin iki uydusundan ise hangisi çıkarılırsa çıkarılsın fark etmez: kalan uydu konumu etkilemez (alıştırma 13.3).
Aynı nedenle onun için $r_i=0$ olur ve test edilemez. (`outlier_test="residual"` basit testi seçer.)

Bunun ne kadar işe yaradığı, on iki istasyonun gerçek ölçüleriyle denendi (GPS, ionosphere-free). Tek bir uydunun iki koduna da 60 m eklendi, toplam 4255 durumda:

| uydu sayısı | basit test: doğru uydu çıkarıldı | yanlış uydu | redundancy ile: doğru uydu çıkarıldı | yanlış uydu | hiçbiri, epok işaretlendi |
|---:|---:|---:|---:|---:|---:|
| 5 | %17 | %39 | %0 | %1 | %72 |
| 6 | %42 | %40 | %77 | %1 | %18 |
| 7 | %68 | %24 | %98 | %1 | %1 |
| 8 | %86 | %13 | %100 | %0 | %0 |
| 9 | %93 | %6 | %100 | %0 | %0 |

Öteki durumlarda hata sınırların altında kaldı. Beş uyduyla basit test, doğru uyduyu ancak beş yüzlü bir zar kadar bulabiliyor.

Kötü uydunun olmadığı günlerde iki test de pratikte aynı konumları verir. Birçok uzaklığın aynı anda kötü olduğu şehirlerde kazanç küçüktür ve bu istisna vazgeçilmezdir. O olmadan uydular tek tek çıkarılır, sonunda dört tane kalır ve
bunlar, hataları ne olursa olsun birbirine kusursuz uyar: yalnız GPS ile altı sürüşte medyan hata küçüldü, ama RMS 101 m'den 219 m'ye çıktı. Bu istisnayla RMS 103 m'dir ve epokların %6.8'i işaretlenir ([çalışma](https://github.com/PyGnssLab/pygnsslab/tree/main/studies/single_point)).
[14.7 kısmı](14-data-quality.md#147-outlier-testleri-üzerine-bir-ders) aynı tuzağı faz için ele alır.

## 13.9 Gerçek verilerle bir örnek

Depoda, ZIMM istasyonunun (Zimmerwald, İsviçre) üç saatlik ölçüleri ve o saatlerin yayın efemerisleri vardır. Bir epoku
kendi birkaç satırımızla hesaplıyoruz. pygnsslab'a yalnızca dosyaların okunmasını ve uyduların konumunu ([7. bölüm](07-orbits.md)) bırakıyoruz.

```python
from pygnsslab import io
from pygnsslab.coords import azimuth_elevation, ecef_to_geodetic, enu_rotation
from pygnsslab.orbits.broadcast import BroadcastEphemeris

data = "tests/data/"
obs = io.read_rinex_obs(data + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
nav = io.read_rinex_nav(data + "brdc1000.24n.gz")
eph = BroadcastEphemeris(nav)
known = np.array([4331296.7974, 567556.2244, 4633134.1571])            # coordinates of the station, good to millimetres

k = 120                                                                # 01:00
g = obs.systems["G"]
rows = (g.epoch_idx == k) & np.isfinite(g.values[:, [g.codes.index("C1C"), g.codes.index("C2W")]]).all(axis=1)
names = [str(g.sats[i]) for i in g.sat_idx[rows]]
P1, P2 = g.values[rows, g.codes.index("C1C")], g.values[rows, g.codes.index("C2W")]
f1, f2 = 1575.42e6, 1227.60e6
a, b = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
P_if = a * P1 + b * P2

t = obs.epochs[k]
_, dts = eph.state(names, t, -P_if / C)                                # satellite clock, first approximation
xs, dts = eph.state(names, t, -P_if / C - dts)                         # position and clock at the time of emission (13.9)
ang = OMEGA * P_if / C                                                 # rotation of the Earth during the travel time

r, clock = np.zeros(3), 0.0
print(" iteration      step [m]    height [m]     clock [m]")
for it in range(1, 8):
    if np.linalg.norm(r) > 6e6:
        ang = OMEGA * np.linalg.norm(xs - r, axis=1) / C
    x = np.column_stack([np.cos(ang) * xs[:, 0] + np.sin(ang) * xs[:, 1], np.cos(ang) * xs[:, 1] - np.sin(ang) * xs[:, 0], xs[:, 2]])
    d = x - r
    rho = np.linalg.norm(d, axis=1)
    u = d / rho[:, None]
    T, sinE = 0.0, np.ones(len(names))
    if np.linalg.norm(r) > 6e6:                                        # near the surface: troposphere and weights
        lat, lon, h = (float(v) for v in ecef_to_geodetic(r))
        sinE = u @ enu_rotation(lat, lon)[2]
        pressure, temp = 1013.25 * (1 - 2.2557e-5 * h)**5.2568, 288.15 - 6.5e-3 * h
        e = 6.108 * 0.5 * np.exp((17.15 * temp - 4684) / (temp - 38.45))
        zenith = 0.0022768 * pressure / (1 - 0.00266 * np.cos(2 * lat) - 0.28e-6 * h) + 0.002277 * (1255 / temp + 0.05) * e
        T = zenith * 1.001 / np.sqrt(0.002001 + sinE**2) if -1000 < h < 20000 else 0.0
    A = np.column_stack([-u, np.ones(len(names))])
    w = np.maximum(sinE, 0.1)**2
    dx = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * (P_if - (rho + clock - C * dts + T))))
    r, clock = r + dx[:3], clock + dx[3]
    print(f"{it:6d} {np.linalg.norm(dx[:3]):16.4f} {float(ecef_to_geodetic(r)[2]):14.3f} {clock:13.3f}")
```

```text
 iteration      step [m]    height [m]     clock [m]
     1     7698331.8779    1331309.861   1368574.284
     2     1277966.4542      55266.334     56527.953
     3       54957.7355       1055.485        98.084
     4         103.6548        954.277        -9.352
     5           0.0739        954.204        -9.449
     6           0.0001        954.204        -9.449
     7           0.0000        954.204        -9.449
```

İlk iterasyonlar simülasyondekilere benziyor. İkinciden itibaren doğrultular, ağırlıklar için yeterince iyidir. Dördüncüden itibaren yükseklik makuldür ve troposfer devreye girer.

Şimdi residual'lara bakıyor, sonucu bilinen koordinatlarla ve yazılımın `spp` fonksiyonuyla karşılaştırıyoruz:

```python
from pygnsslab.positioning.spp import SPPConfig, spp

lat, lon, h = (float(v) for v in ecef_to_geodetic(known))
v = P_if - (rho + clock - C * dts + T) - A[:, :3] @ dx[:3]
for name, s, res in zip(names, sinE, v):
    print(f"{name}  elevation {np.degrees(np.arcsin(s)):5.1f} deg   residual {res:6.2f} m")
sol = spp(obs, eph, nav, SPPConfig(systems="G"))
print("ours minus known, E N U [m]:", np.round(enu_rotation(lat, lon) @ (r - known), 2))
print(f"ours minus software: {1e3 * np.linalg.norm(r - sol.xyz[k]):.2f} mm    PDOP {sol.pdop[k]:.2f}")
```

```text
G20  elevation  66.4 deg   residual   0.90 m
G30  elevation  83.1 deg   residual  -0.59 m
G11  elevation  18.8 deg   residual  -0.98 m
G07  elevation  54.7 deg   residual  -0.20 m
G13  elevation  35.7 deg   residual  -0.82 m
G14  elevation  25.9 deg   residual  -0.60 m
G22  elevation  10.2 deg   residual   0.93 m
G05  elevation  49.8 deg   residual   0.32 m
G09  elevation  22.1 deg   residual   1.67 m
ours minus known, E N U [m]: [ 0.19  2.5  -2.14]
ours minus software: 0.00 mm    PDOP 2.05
```

Programımız ile yazılım, milimetrenin küçük bir kesrine kadar uyuşuyor; bu epokta ikisi de gerçek konumdan 3 m kadar uzakta. Bu, programın bir hatası değil, yöntemin doğruluğudur.

Sırada bütün epoklar var: iyonosfer için dört yöntemle ve bir kez de [7. bölümdeki](07-orbits.md) hassas yörünge ve saatlerle:

```python
from pygnsslab.orbits.precise import PreciseEphemeris

gim = io.read_ionex(data + "COD0OPSFIN_20241000000_GIM_sample.INX.gz")
precise = PreciseEphemeris(io.read_sp3(data + "COD0OPSFIN_20241000000_ORB_sample.SP3.gz"),
                           io.read_rinex_clk(data + "COD0OPSFIN_20241000000_CLK_sample.CLK.gz"))
print("ionosphere  orbits       mean E     N     U  [m]    scatter E     N     U  [m]")
for option, orbits in (("iono-free", eph), ("klobuchar", eph), ("ionex", eph), ("none", eph), ("iono-free", precise)):
    q = spp(obs, orbits, nav, SPPConfig(systems="G", ionosphere=option), ionex=gim).statistics(known)
    print(f"{option:12s}{orbits.name:12s}" + "".join(f"{x:7.2f}" for x in q["mean"]) + "       " + "".join(f"{x:7.2f}" for x in q["std"]))
```

```text
ionosphere  orbits       mean E     N     U  [m]    scatter E     N     U  [m]
iono-free   broadcast     -0.05   0.98  -0.28          0.54   0.95   1.75
klobuchar   broadcast     -0.07   0.93  -0.12          0.20   0.38   0.46
ionex       broadcast      0.03   0.51  -0.73          0.23   0.40   0.76
none        broadcast     -0.07   0.96   2.51          0.21   0.43   0.50
iono-free   precise        0.11   0.47  -0.30          0.39   0.84   1.94
```

Bu, 13.7 kısmını doğruluyor. Düzeltme yapılmazsa yükseklik 2.5 m fazla çıkıyor; üç düzeltmenin her biri bunun çoğunu gideriyor. Ionosphere-free çözümün saçılması ötekilerin iki ile dört katı;
kombinasyonun bedeli budur. Bunlar gece yarısından sonraki saatlerdir; iyonosfer sakindir ve basit yayın modeli bile iyi iş görür. Öğle saatlerinde ve etkin yıllarda tablo farklı olurdu.
Kuzey bileşeni bütün çözümlerde bir metreye varan miktarda kayıktır. Bunun yarısı hassas yörünge ve saatlerle kayboluyor: yayın yörünge ve saatlerinin hataları üç saatte pek değişmez ve ortalama alınarak yok olmaz.

Bir şey şaşırtıcı: hassas yörünge ve saatlerle de yükseklik eskisi kadar saçılıyor. Nedeni, uyduların kod bias'larıdır. Hassas saatler `C1W` ve `C2W` kodlarına aittir, alıcı ise `C1C` verir. Yayımlanmış bias'ları ölçülerden çıkarıyor ve
hesabı tekrarlıyoruz; bu kez tek frekans ve harita ile de:

```python
import copy

osb = io.read_bias(data + "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz")
corrected = copy.deepcopy(obs)
v = corrected.systems["G"].values
for code in ("C1C", "C2W"):
    b = np.array([osb.find_code_osb(str(s), code, t)[0] or 0.0 for s in g.sats])          # [m] per satellite
    v[:, g.codes.index(code)] -= b[g.sat_idx]
print("precise orbits and clocks       mean E     N     U  [m]    scatter E     N     U  [m]")
for option in ("iono-free", "ionex"):
    for label, o in (("as observed", obs), ("biases subtracted", corrected)):
        q = spp(o, precise, nav, SPPConfig(systems="G", ionosphere=option), ionex=gim).statistics(known)
        print(f"{option:12s}{label:17s}" + "".join(f"{x:7.2f}" for x in q["mean"]) + "       " + "".join(f"{x:7.2f}" for x in q["std"]))
```

```text
precise orbits and clocks       mean E     N     U  [m]    scatter E     N     U  [m]
iono-free   as observed         0.11   0.47  -0.30          0.39   0.84   1.94
iono-free   biases subtracted   0.27  -0.34   0.78          0.49   0.59   1.08
ionex       as observed        -1.37   0.76  -2.58          0.31   1.63   4.08
ionex       biases subtracted   0.13  -0.01  -0.03          0.19   0.31   0.64
```

Tek frekansta her şeyi bias'lar belirliyor. Onlar olmadan sonuç, grup gecikmesini içeren yayın mesajıyla elde edilenden daha kötü. Onlarla ise en iyisi: hiçbir faz ölçüsü olmadan yatay konumda birkaç desimetre, yükseklikte 0.6 m.

Bir düzeltme hâlâ eksik. Hassas yörüngeler uydunun kütle merkezine aittir, sinyal ise antenden çıkar ([11.3 kısmı](11-antennas.md#113-uydu-antenleri)). Bu ofset bütün uydularda aynı olsaydı alıcı saatine geçerdi. Ama GPS'in ionosphere-free kombinasyonu için 0.6 m (Block IIR-M)
ile 2.0 m (Block III) arasında değişir ve farklar konuma geçer. Dosyalar verilirse `spp` fonksiyonu bias'ları ve ofsetleri uygular:

```python
atx = io.read_antex(data + "igs20_2309_satellites_sample.atx.gz")
print("precise orbits, clocks, biases  mean E     N     U  [m]    scatter E     N     U  [m]")
for option in ("iono-free", "ionex"):
    for label, antennas in (("centre of mass", None), ("antenna", atx)):
        q = spp(obs, precise, nav, SPPConfig(systems="G", ionosphere=option), ionex=gim, bias=osb, antex=antennas).statistics(known)
        print(f"{option:12s}{label:17s}" + "".join(f"{x:7.2f}" for x in q["mean"]) + "       " + "".join(f"{x:7.2f}" for x in q["std"]))
```

```text
precise orbits, clocks, biases  mean E     N     U  [m]    scatter E     N     U  [m]
iono-free   centre of mass      0.27  -0.34   0.78          0.49   0.59   1.08
iono-free   antenna             0.06   0.13   0.52          0.36   0.47   1.02
ionex       centre of mass      0.13  -0.01  -0.03          0.19   0.31   0.64
ionex       antenna             0.02   0.24  -0.52          0.12   0.16   0.46
```

Saçılma bütün bileşenlerde küçülüyor. Ortalamalar pek bir şey söylemez, çünkü troposferin ve haritanın hataları üç saat içinde neredeyse değişmez. Bütün bir gün etkiyi daha iyi gösterir: dünyanın her yanından 29 istasyonda (GPS, ionosphere-free, 2026-10-13) hata (RMS, 3D) 2.01 m'den 1.55 m'ye iniyor. Yayın mesajıyla 1.87 m.
Yani ofsetler olmadan hassas ürünler, 29 istasyonun 23'ünde yayın mesajından *daha kötüydü*; ofsetlerle 28'inde daha iyi ([çalışma](https://github.com/PyGnssLab/pygnsslab/tree/main/studies/single_point)).

## 13.10 Doğruluğu ne sınırlar

*Kullanıcı eşdeğer uzaklık hatası* (user equivalent range error), bir pseudorange'de kalan bütün hataların uzaklık üzerindeki izdüşümlerinin toplamıdır ([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 10. bölüm). Bağımsız hataların kareleri toplanır:

| kaynak, tipik büyüklük [m] | iki frekans | tek frekans, yayın modeli |
|---|---:|---:|
| yayın yörüngesi ve saati | 0.5 ile 1 arası | 0.5 ile 1 arası |
| iyonosfer | 0.0 | 1 ile 5 arası |
| troposfer, modelden sonra | 0.2 | 0.2 |
| alıcı gürültüsü ve multipath | 0.3 × 3 = 0.9 | 0.3 |
| toplam | 1.1 ile 1.4 arası | 1.2 ile 5 arası |

Bunlar büyüklük mertebeleridir, ölçülmüş değerler değildir. Konum hatası (13.17) ile bulunur. HDOP 1.1 ve VDOP 1.7 ise iki frekans için yatayda 1.3 m,
yükseklikte 2.2 m bekleriz. Yukarıdaki gerçek veriler, kayıklık ve saçılma birlikte alınınca, yaklaşık 1.5 m ve 1.8 m veriyor.

Hatalar zaman içinde farklı davranır ve bu, ortalama alırken önemlidir. Alıcı gürültüsü saniyeden saniyeye bağımsızdır. Multipath dakikalar içinde değişir. Yayın yörünge ve
saatlerinin hataları bir saatte ya da daha uzun sürede değişir. On dakikalık konumların ortalaması birincisini giderir, ikincisini azaltır, üçüncüsünü olduğu gibi bırakır. Hassas yörünge ve saatler üçüncüsünü de giderir. Kodun
gürültüsünden ve multipath'inden kurtulmak için ise taşıyıcı faz gerekir.

## 13.11 Kodu fazla yumuşatmak

Taşıyıcı faz, uzaklığın *değişimini* milimetre düzeyinde ölçer. Bilinmeyen sabiti ambiguity'dir. Kod ise uzaklığın kendisini ölçer, ama gürültülü olarak. İkisini birleştiriyoruz.
Faz, uzaklığın son epoktan beri ne kadar değiştiğini söylüyorsa eski kod ölçüleri şimdiki epoka taşınabilir ve ortalamaları alınabilir. Buna *Hatch filtresi* denir ([Hatch, 1982][hatch-1982]). $P_k$ ve
$L_k$ metre cinsinden olmak üzere:

```math
\bar P_k=\frac1k\,P_k+\Bigl(1-\frac1k\Bigr)\bigl(\bar P_{k-1}+L_k-L_{k-1}\bigr),\qquad \bar P_1=P_1 . \tag{13.22}
```

İki taraftan $L_k$'yi çıkarırsak bunun ne olduğunu görürüz:

```math
\bar P_k-L_k=\frac1k\,(P_k-L_k)+\Bigl(1-\frac1k\Bigr)\bigl(\bar P_{k-1}-L_{k-1}\bigr)
\quad\Rightarrow\quad
\bar P_k=L_k+\frac1k\sum_{i=1}^{k}(P_i-L_i). \tag{13.23}
```

Bu, kod eksi fazın yürüyen ortalamasının (running mean) o anki faza eklenmesidir. Başka bir deyişle: ambiguity'yi kestirmek için kod ile faz arasındaki farkın ortalaması alınır,
sonra işi faz devralır. $\bar P_k$'nin gürültüsü $\sigma_P/\sqrt k$'dir.

Tek frekansta bir pürüz vardır. İyonosfer kodu geciktirir, fazı ise ilerletir; bu yüzden $P-L$, $2I$'yı içerir. $I$ değişince $2I$'nın ortalaması $2I$'nın o anki değeri olmaz. Çoğunlukla
ortalamanın uzunluğu $m$ epokla sınırlanır, yani $1/k$'nın $1/m$'nin altına inmesine izin verilmez. Gecikme epok başına $\Delta I$ kadar değişiyorsa $d_k=\bar P_k-(\rho_k+I_k)$ hatası (13.22)'den şöyle bulunur:

```math
d_k=\Bigl(1-\frac1m\Bigr)\bigl(d_{k-1}-2\,\Delta I\bigr)\quad\Rightarrow\quad d_\infty=-2\,(m-1)\,\Delta I . \tag{13.24}
```

İlk denklem, $\bar P_{k-1}+L_k-L_{k-1}-\rho_k-I_k=d_{k-1}+I_{k-1}-\Delta I-I_k=d_{k-1}-2\Delta I$ olduğu için geçerlidir. İkincisi $d_k=d_{k-1}=d_\infty$ yazınca çıkar. 1 mm/s'lik değişim ve
100 s'lik ortalama ile bias 20 cm'dir. Kod ve fazın ionosphere-free kombinasyonlarıyla bu sorun ortaya çıkmaz, ama gürültü üç kat daha büyüktür.

```python
rng = np.random.default_rng(5)
n, dI, m = 3600, 1e-3, 100                                             # one hour at 1 Hz, ionosphere grows by 1 mm/s
I = 3.0 + dI * np.arange(n)
distance = 2.2e7 + 300.0 * np.arange(n)
code = distance + I + 0.3 * rng.standard_normal(n)
phase = distance - I + 12345.678 + 0.002 * rng.standard_normal(n)
smooth = code.copy()
for i in range(1, n):
    q = max(1 / (i + 1), 1 / m)
    smooth[i] = q * code[i] + (1 - q) * (smooth[i - 1] + phase[i] - phase[i - 1])
late = slice(600, None)
print(f"code:     scatter {np.std((code - distance - I)[late]):.3f} m, mean {np.mean((code - distance - I)[late]):.3f} m")
print(f"smoothed: scatter {np.std((smooth - distance - I)[late]):.3f} m, mean {np.mean((smooth - distance - I)[late]):.3f} m"
      f"   (13.24): {-2 * (m - 1) * dI:.3f} m")
```

```text
code:     scatter 0.301 m, mean 0.011 m
smoothed: scatter 0.018 m, mean -0.189 m   (13.24): -0.198 m
```

pygnsslab böyle bir filtre kullanmaz. Yumuşatma her uyduyu tek başına ele alır ve ağırlıklara önceden karar verir. [15. bölümdeki](15-precise-point-positioning.md)
Kalman filtresi aynı işi daha iyi yapar: her uydunun ambiguity'sini bir bilinmeyen olarak taşır, bütün uyduların kod ve fazını birlikte kullanır, her ambiguity'nin
ne kadar kesin olduğunu bilir ve uyduların hareketinden öğrenir. Yumuşatılmış kod, küçük bir işlemcinin gerçek zamanlı konum vermesi gereken yerlerde iyi bir çözümdür.

## 13.12 Doppler kaymasından hız

### Alıcı ne ölçer

Bir dalga kaynağı yaklaşırken saniyede, gönderilenden daha çok dalga tepesi gelir. Alıcının tracking loop'u taşıyıcıyı izler ve alınan frekans ile nominal frekans
arasındaki farkı, yani Doppler kayması $D$'yi verir; uydu yaklaşırken pozitiftir ([Romero, 2020][romero-2020]). Metre cinsinden faz uzaklıkla birlikte büyür;
bağıntı bu yüzden şöyledir:

```math
-\lambda D=\frac{dL}{dt}=\dot\rho+c\,\dot{dt}_r-c\,\dot{dt}^s+\dot T-\dot I ,\tag{13.25}
```

Bu, faz denkleminin zamana göre türevidir. Ambiguity sabit olduğu için ortadan kalkmıştır. Sol taraf, m/s cinsinden *uzaklığın değişim hızıdır* (range rate).

![Bir uydunun tek bir geçişi sırasında yükseklik açısı ve uzaklığının değişim hızı](figures/ch13-range-rate.svg)

*Benzetimle üretilmiş bir uydunun, 47° kuzey enleminde duran bir alıcının üzerinden bir geçişi. Uydu yaklaşırken uzaklık kısalır ve alınan frekans nominal frekanstan
yüksektir; en yüksek noktanın yakınında uzaklığın değişim hızı sıfırdan geçer.*

Terimlerin büyüklüğü: duran bir alıcı için $\dot\rho$ 800 m/s'ye kadar çıkar. Kuvars osilatörlü bir alıcının saat kayma hızı (clock drift) saniyede birkaç metre ile birkaç yüz metre arasındadır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 5. bölüm). Uydu saati
$10^{-12}$ ile $10^{-11}$ s/s arasında bir hızla kayar, yani 0.3 ila 3 mm/s. Troposfer $T_z\cos E \dot E/\sin^2E$ kadar değişir: $\dot E=10^{-4}$ rad/s ile bu, 45°'de 0.3 mm/s, 10°'de 8 mm/s'dir.

### Uzaklığın değişimi

Hiçbir şeyin dönmediği inersiyal bir sistemde sinyal uydudan $\mathbf r^s(t-\tau)$'da ayrılır ve $\mathbf r_r(t)$'ye varır; burada $\tau=\rho/c$'dir.
$\rho(t)=\lVert\mathbf r^s(t-\tau)-\mathbf r_r(t)\rVert$ ifadesinin alınma anına göre türevini alıyoruz. (13.3)'teki gibi:

```math
\dot\rho=\mathbf u\cdot\bigl[\dot{\mathbf r}^s\,(1-\dot\tau)-\dot{\mathbf r}_r\bigr],\qquad \dot\tau=\dot\rho/c . \tag{13.26}
```

$1-\dot\tau$ çarpanı, uydu uzaklaşırken gönderilme anı alınma anından biraz daha yavaş ilerlediği için ortaya çıkar. $\dot\rho$ için çözüyoruz:

```math
\dot\rho=\frac{\mathbf u\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r)}{1+\mathbf u\cdot\dot{\mathbf r}^s/c} . \tag{13.27}
```

Payda 1'den en çok $3\times10^{-6}$ kadar farklıdır. Bu, uzaklığın değişim hızını 2 mm/s'ye kadar değiştirir.

Koordinatlarımız inersiyal değildir, Dünya ile birlikte döner. Dünya üzerinde sabit duran bir nokta, inersiyal sistemde $\boldsymbol\omega\times\mathbf r$ hızıyla hareket eder. Genel olarak:

```math
\dot{\mathbf r}^{\text{inersiyal}}=\mathbf v+\boldsymbol\omega\times\mathbf r ,\qquad \boldsymbol\omega=(0,0,\omega)^\top , \tag{13.28}
```

Burada $\mathbf v$, Dünya'ya bağlı koordinatlardaki hızdır ([3. bölüm](03-coordinates.md)). Ekvatorda $\omega r$, 465 m/s'dir. (13.28)'i hem uydu (13.3 kısmının 4. adımındaki gibi alınma anının eksenlerine döndürülmüş olarak) hem de
alıcı için kullanıyoruz.

Şimdi aradığımızı ayırıyoruz. Alıcının katkısı $-\mathbf u\cdot(\mathbf v_r+\boldsymbol\omega\times\mathbf r_r)$'dir. Bunun ikinci kısmı bilinir. (13.25)'in sağ tarafının tamamının, saati kusursuz ve duran
bir alıcı için hesaplanmış değeri $m^s$ olsun. O zaman her uydu için şu geçerlidir:

```math
-\lambda D^s-m^s=-\mathbf u^s\cdot\mathbf v_r+c\,\dot{dt}_r+\varepsilon . \tag{13.29}
```

Bu tam olarak (13.4)'ün biçimidir. Tasarım matrisi konumunkiyle aynıdır ve dört uydu yeter ([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 2.6 kısmı; [Wieser, 2007][wieser-2007]). Denklem $\mathbf v_r$'ye göre doğrusal olduğu için iterasyon gerekmez. (Alıcının hızı ile
$\mathbf u\cdot\dot{\mathbf r}^s/c$'nin çarpımını ihmal ediyoruz; bir otomobil için 0.1 mm/s'dir.) Bütün uydu sistemleri *tek* bir saat kayma hızını paylaşır. Sistemler arası bias bir sabittir, sabitin türevi de sıfırdır.

### Yazılımın püf noktası

Yukarıdaki formüller doğrudur, ama bir terimi unutmak kolaydır: uydunun efemeristen gelen hızı, Dünya'nın dönmesi, (13.27)'deki çarpan, uydu saatinin kayma hızı, bu saatin görelilik düzeltmesinin
değişimi. Yazılım başka bir yol izler. Elinde, pseudorange'i bütün etkileriyle hesaplayan bir fonksiyon vardır. Bu yüzden duran bir alıcının pseudorange'ini epoktan yarım saniye önce ve yarım saniye sonra hesaplar ve farkını alır:

```math
m^s=\frac{P_0^s(t+h)-P_0^s(t-h)}{2h},\qquad h=0.5\ \text{s}. \tag{13.30}
```

Uzaklığın modelinde ne varsa, değişim hızının modelinde de kendiliğinden ve doğru işaretle bulunur. Bu *merkezi farkın* (central difference) hatası, uzaklığın üçüncü türevinin $h^2/6$ katıdır
([ek A](appendix-a-mathematics.md)). Üçüncü türev en çok $2\times10^{-5}$ m/s³'tür; bu da saniyede bir mikrometre verir. Son örneğin uyduları için bunu açık formüllerle karşılaştırıyoruz:

```python
from pygnsslab.models.satellite import sagnac_rotate
from pygnsslab.positioning.velocity import _range_rates

model, xs = _range_rates(eph, names, t, known, np.full(len(names), 0.075))          # the software: (13.30)
tau = np.linalg.norm(xs - known, axis=1) / C
pos, dt0, vel = eph.state(names, t, -tau, velocity=True)
omega = np.array([0.0, 0.0, OMEGA])
rs, vs = sagnac_rotate(pos, tau), sagnac_rotate(vel, tau)                          # axes at reception
vs = vs + np.cross(omega, rs)                                                      # inertial (13.28)
u = (rs - known) / np.linalg.norm(rs - known, axis=1)[:, None]
rate = np.sum(u * (vs - np.cross(omega, known)), axis=1) / (1 + np.sum(u * vs, axis=1) / C)
drift = (eph.state(names, t, 0.5)[1] - eph.state(names, t, -0.5)[1]) * C
print("sat   elevation   range rate   satellite clock   sum        software minus sum [mm/s]")
for i, s in enumerate(names):
    print(f"{s}{np.degrees(np.arcsin(sinE[i])):9.1f}{rate[i]:15.4f}{-drift[i]:14.4f}{rate[i] - drift[i]:14.4f}{1e3 * (model[i] - rate[i] + drift[i]):12.2f}")
```

```text
sat   elevation   range rate   satellite clock   sum        software minus sum [mm/s]
G20     66.4        94.9153        0.0005       94.9158       -0.00
G30     83.1       -40.7259       -0.0023      -40.7282       -0.00
G11     18.8       617.1745        0.0033      617.1778       -0.00
G07     54.7       324.2238        0.0010      324.2248       -0.00
G13     35.7      -494.0505       -0.0002     -494.0506        0.00
G14     25.9      -607.3207       -0.0033     -607.3240        0.00
G22     10.2      -674.0042        0.0028     -674.0015       -0.00
G05     49.8      -356.2697        0.0009     -356.2688        0.00
G09     22.1       563.7751       -0.0038      563.7712        0.00
```

### Doğruluk

Bir tracking loop fazı yaklaşık bir milimetre hassasiyetle ölçer. Bir saniyelik aralıkta bu, uzaklığın değişim hızında birkaç mm/s verir; (13.17) hız için de geçerlidir. Yazılımın formal modeli
zenitte 3 cm/s kullanır, çünkü basit alıcıların loop'ları ve hareket sırasındaki yansımalar daha kötüdür. Yeterince uydu varsa saçılmayı residual'lardan alır.

pygnsslab ile ölçülen değerler: hareket etmeyen JOZE istasyonunda, GPS, Galileo ve BeiDou ile 1 Hz'lik 3000 epokun saçılması doğuda 2.3 mm/s, kuzeyde 2.7 mm/s, yükseklikte 6.0 mm/s'dir; ortalama 1 mm/s'nin altındadır. Yalnızca GPS
ile bunlar 4.7, 4.9 ve 16.6 mm/s'dir. Bunu konumla karşılaştırın: kod bir metre verir, Doppler kayması ise saniyede milimetreler. Aradaki fark dalga boylarının farkıdır: kod için yüzlerce metre, taşıyıcı için 0.19 m.

**İyi bir konum gerekli mi?** $\mathbf u$ doğrultusu alıcının konumuna bağlıdır. Konum $\boldsymbol\delta$ kadar hatalıysa:

```math
\delta\dot\rho=\frac{\partial(\mathbf u\cdot\mathbf v)}{\partial\mathbf r_r}\cdot\boldsymbol\delta
=-\frac{\mathbf v_\perp\cdot\boldsymbol\delta}{\rho},\qquad \mathbf v=\mathbf v^s-\mathbf v_r, \tag{13.31}
```

Burada $\mathbf v_\perp$, bağıl hızın bakış doğrultusuna dik kısmıdır. İki hızı da Dünya'ya bağlı sistemde alıyoruz, çünkü orada duran bir alıcının hızı, onu nerede varsayarsak varsayalım, sıfırdır.
Uydular o zaman 2.7 ile 3.2 km/s arasında hızlarla hareket eder; böylece 10 m'lik konum hatası, uzaklığın değişim hızını en çok $3200\cdot10/(2.0\times10^7)=1.6$ mm/s değiştirir. Bütün uyduların alıcı hızına birlikte etkisi yaklaşık 1 ile 2 mm/s arasındadır.
Tek noktadan belirlenen bir konum yeterince iyidir. Aynı akıl yürütme zaman için de geçerlidir: uzaklığın değişim hızı saniyede 0.15 m/s'ye kadar değişir; demek ki zaman etiketindeki 1 ms'lik bir hata 0.15 mm/s eder.

```python
rng = np.random.default_rng(7)
R = enu_rotation(lat, lon)
v_true = R.T @ np.array([12.0, -20.0, 0.5])                                         # a car: E, N, U [m/s]
lam = C / f1
D = -(model - u @ v_true + 35.0 + 0.003 / sinE * rng.standard_normal(len(names))) / lam   # clock drift 35 m/s, noise 3 mm/s
A = np.column_stack([-u, np.ones(len(names))])
w = sinE**2
for shift in (0.0, 10.0):                                                           # position good, or 10 m too high
    m = _range_rates(eph, names, t, known + R.T @ np.array([0, 0, shift]), np.full(len(names), 0.075))[0]
    x = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * (-lam * D - m)))
    print(f"position {shift:4.0f} m too high: velocity E N U {np.round(R @ x[:3], 4)} m/s, clock drift {x[3]:.4f} m/s")
```

```text
position    0 m too high: velocity E N U [ 12.0036 -20.0024   0.4943] m/s, clock drift 34.9949 m/s
position   10 m too high: velocity E N U [ 12.0043 -20.0023   0.4948] m/s, clock drift 34.9953 m/s
```

## 13.13 Sık yapılan hatalar

* **Gönderilme anı.** Zaman etiketinden $P/c$ yerine $\rho/c$ çıkarmak, alıcı saat hatası kadar yanlış olur. 1 ms'lik hatada uydu 4 m'ye kadar kayar, üstelik her uydu için aynı doğrultuda değil.
* **İşaretler.** Alıcının saati ileriyse pseudorange fazla uzundur (+). Uydunun saati ileriyse fazla kısadır (−). $\mathbf u$ uyduya doğruysa tasarım matrisinin satırında $-\mathbf u$ bulunur.
* **DOP doğruluk değildir.** Bir çarpandır. Çok iyi bir PDOP, 50 m'lik bir yansımaya karşı işe yaramaz.
* **Grup gecikmesi** tek frekans için gereklidir ve saatin ait olduğu kombinasyona uygulanmamalıdır (GPS: L1 ve L2'de P(Y); Galileo: E1 ile mesajdaki eşi). *Başka* her kombinasyonda, kombinasyonun katsayılarıyla çarpılarak uygulanması gerekir: GPS L1 ve L5 ya da saati yalnızca B3I'ya ait olan BeiDou'nun herhangi bir çifti ([BeiDou ICD][beidou-icd]). O olmadan B1C ve B2a'dan elde edilen konumlar 20 m, onunla 1 ile 2 m arası hatalıdır (medyan, 3D, bir günde iki istasyon).
* **Anteni unutulan hassas yörüngeler.** Bunlar kütle merkezine aittir. Ofsetler de ölçüler gibi birleştirilmelidir: bir Block III uydusunun ofseti L1'de 1.2 m, L2'de 0.7 m'dir ve bu, ionosphere-free kombinasyon için 1.2 m değil, 1.9 ile 2.0 m arası eder.
* **İyi bir formal doğruluk**, bütün uyduların paylaştığı ya da tekrarlanan hatalar hakkında hiçbir şey kanıtlamaz. Formal sigma yalnızca $\sigma_0$ ile ona söylediğimizi bilir.
* **Faz farklarından Doppler.** İki fazın farkının aralığa bölümü, aralık boyunca ortalama hızdır. Doppler ölçüsü ise, alıcıdan alıcıya değişmek üzere, ya tek bir epoka ya da o epoktan hemen önceki zamana aittir.

## Özet

* Pseudorange'den modelleyebildiğimiz her şeyi çıkarınca geriye $-\mathbf u\cdot\delta\mathbf r+\delta(c dt_r)$ kalır, (13.4). Bilinmeyenler üç koordinat ve uydu sistemi başına bir saattir.
* Uydular uzakta olduğu için iterasyon Dünya'nın merkezinden başlayıp yaklaşık beş adımda yakınsar.
* Gönderilme anı, zaman etiketi eksi $P/c$ eksi uydu saat hatasıdır. Alıcı saati gerekmez.
* $\mathbf G=(\mathbf A^\top\mathbf A)^{-1}$ DOP değerlerini verir. Bütün DOP değerleri $1/\sqrt n$ ile küçülür.
* Yükseklik yatay konumdan 2 kat ve daha fazla kötüdür, çünkü yükseklik ile saati yalnızca $\sin E$'nin değişimi ayırır: $G_{UU}=1/(n\mathrm{var}(\sin E))$.
* Ionosphere-free kombinasyon metrelerce bias'ı giderir, gürültüyü üç katına çıkarır.
* Tek noktadan belirlenen konumların doğruluğu 1 ile 2 m arası, Doppler kaymasından elde edilen hızınki saniyede milimetrelerle santimetreler arasıdır.
* Uzaklığın değişim hızı, modellenen pseudorange'in farkı alınarak hesaplanabilir. Bu, modelin bütün etkilerini içerir.

## Alıştırmalar

**13.1** Bir alıcı saati 0.5 ms ileridir. Bütün pseudorange'ler kaç kilometre hatalıdır? Gönderilme anını (13.9) olmadan, zaman etiketi eksi gerçek yolculuk süresi olarak hesaplasaydınız uydu konumları ne kadar hatalı olurdu? (Uydunun hızı: 3.9 km/s.)

**13.2** Dört uydu 0°, 90°, 180°, 270° azimutlarında, hepsi 45° yükseklik açısında duruyor. Yükseklik ve saat için çözüm bulunmadığını gösterin. Zenitte beşinci bir uydu beliriyor. HDOP ve VDOP'u (13.18) ve (13.19) ile elle hesaplayın.

**13.3** Yalnızca bir uydusu görünen bir uydu sisteminin, kendi saati varsa ne konumu ne de kovaryansını değiştirdiğini gösterin.

**13.4** Uzaklık hatası 1.2 m, HDOP 0.9, VDOP 1.6'dır. Yatayda ve düşeyde hangi hataları beklersiniz? (13.18)'e göre bu HDOP, 10°'lik bir sınırın üstüne eşit dağılmış kaç uydu gerektirir?

**13.5** Bütün pseudorange'lere bir sabit eklenirse (13.6)'dan elde edilen konumun değişmediğini kanıtlayın. Buna göre hangi hata kaynakları zarar vermez?

**13.6** (13.24)'ü ionosphere-free kombinasyonlar için türetin ve bias'ın sıfır olduğunu gösterin.

**13.7** (Bilgisayar) `dops` fonksiyonunu iki uydu sistemine genişletin: GPS olarak `satellites(t)`, Galileo olarak `satellites(t, 3, 8, 29.6e6, np.radians(56))` uydularını, her birini kendi saatiyle kullanın. Bir gün boyunca, 30°'lik sınırla elde edilen medyan PDOP'u şu durumlar için karşılaştırın: yalnız GPS, iki sistem birlikte ve iki saatle, iki sistem birlikte ve tek saatle.

**13.8** Bir tren 80 m/s ile gidiyor. $\mathbf u\cdot\dot{\mathbf r}^s=700$ m/s olan bir uydu için (13.29)'da ihmal edilen çarpım terimi ne kadardır? Doppler kayması varsayılandan 0.5 s önceki bir epoka aitse ve tren 1 m/s² ile fren yapıyorsa hata ne kadar olur?

## Nerede kullanılıyor

* `pygnsslab.positioning.spp`: `spp` fonksiyonu, `SPPConfig` seçenekleri (uydu sistemleri, iyonosfer, yükseklik açısı sınırı, ağırlıklar, outlier testinin sınırları, en büyük PDOP). Bir önceki epokun konumu, sonraki için ilk yaklaşık değerdir.
* `pygnsslab.positioning.velocity`: `doppler_velocity` fonksiyonu, `VelocityConfig` seçenekleri; `_range_rates` (13.30)'dur.
* `pygnsslab.models.troposphere.zenith_delays` ve `simple_mapping`, `pygnsslab.models.ionosphere.klobuchar`, `pygnsslab.orbits.broadcast.BroadcastEphemeris.group_delays`.

Yazılımın basitleştirmeleri: hassas yörüngelerle, uydunun kütle merkezi ile anteni arasındaki ofset
yalnızca kalibrasyonlar verilirse (`antex=`), kod bias'ları da yalnızca `bias=` ile uygulanır (ikisinin neyi değiştirdiğini 13.9 kısmı gösterir). Faz merkezinin yönle değişimi (GPS'in ionosphere-free kombinasyonunda 3 cm'ye kadar) her zaman ihmal edilir; alıcının anteni de öyle: konum, onun faz merkezinin konumudur.
Yayın saatleriyle grup gecikmesi uygulanır. Hız hesabında atmosfer gecikmelerinin değişimi ihmal edilir; bu, yaklaşık 15° yükseklik açısının altında önem kazanır. PDOP ağırlıksız hesaplanır.

## Okuma önerileri

* [IS-GPS-200][is-gps-200] (2022): yayın mesajının, gönderilme anının ve grup gecikmesinin tanımı.
* [Klobuchar (1987)][klobuchar-1987]: iyonosferin yayın modeli.
* [Kaplan ve Hegarty (2017)][kaplan-hegarty-2017]: ders kitabı; 2.6 kısmı hızı ele alır.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: bu bölümün her konusu için standart başvuru kitabı.
* [Øvstedal (2002)][ovstedal-2002]: tek frekans ve hassas ürünlerle neler yapılabildiği.
* [Wieser (2007)][wieser-2007]: GPS'ten hız ve doğruluğu.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[dach-2015]: appendix-e-bibliography.md#dach-2015
[hatch-1982]: appendix-e-bibliography.md#hatch-1982
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[klobuchar-1987]: appendix-e-bibliography.md#klobuchar-1987
[ovstedal-2002]: appendix-e-bibliography.md#ovstedal-2002
[romero-2020]: appendix-e-bibliography.md#romero-2020
[saastamoinen-1972]: appendix-e-bibliography.md#saastamoinen-1972
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wieser-2007]: appendix-e-bibliography.md#wieser-2007
