# 15. Precise point positioning (PPP)

Tek bir alıcı, Dünya'nın herhangi bir yerinde ve referans istasyonu olmadan, konumunu birkaç milimetreye kadar belirleyebilir mi? Evet; yeter ki taşıyıcı fazı kullansın, uyduların
yörüngeleri ve saatleri santimetre düzeyinde bilinsin ve bir santimetreden büyük hiçbir etki unutulmasın. Buna *precise point positioning* (PPP) denir. Bu bölüm
tek noktadan konum belirlemeya ([13. bölüm](13-single-point-positioning.md)), filtreye ([5. bölüm](05-kalman-filter.md)), gözlem denklemlerine ([8. bölüm](08-observation-equations.md)) ve
[9.](09-troposphere.md) bölümden [12.](12-tides.md) bölüme kadar anlatılan modellere dayanır. Burada hepsi bir araya geliyor.

## 15.1 Temel düşünce

Tek noktadan konum belirlemenin doğruluğunu üç şey sınırlar: yayın yörüngeleri ve saatleri (yaklaşık bir metre), atmosfer ve kodun gürültüsü. Birincisini ortadan kaldırmanın iki yolu vardır.

*Bağıl konumlama* (relative positioning), koordinatları bilinen bir noktada ikinci bir alıcı kullanır. İki alıcı da aynı hataları görür; ölçülerinin farkında bu hatalardan neredeyse hiçbir şey kalmaz ([18. bölüm](18-baselines.md)).

*Precise point positioning* ise referans istasyonunun yerine daha iyi bilgi koyar. Analiz merkezleri, dünyanın her yanındaki birkaç yüz istasyonun verisinden bütün uyduların yörüngelerini ve saatlerini hesaplar ve yayımlar. Yörüngeler
2 ile 3 cm arasında bir doğruluktadır; saatler de $c$ ile çarpıldığında buna yakındır ([Johnston vd., 2017][johnston-2017]). Bu ürünlerle dünyadaki her alıcı kendi konumunu tek başına belirleyebilir ([Zumberge vd., 1997][zumberge-1997]; [Kouba ve Héroux, 2001][kouba-heroux-2001]).
Bir bakıma referans istasyonu dünya çapındaki ağın kendisidir, ürünler de onu alıcıya taşıyan araçtır.

Peki karşılığında ne vermemiz gerekir? Birbirine yakın iki istasyon arasında fark almak, biz farkına bile varmadan pek çok etkiyi yok eder: uydunun anten ofsetini, katı Yer gelgitini, fazın wind-up'ını, troposferin büyük bölümünü. Tek
alıcı ise bunları tam boyuyla görür. Bu yüzden PPP, birkaç milimetreden büyük her şey için eksiksiz bir model ister ([Kouba ve Héroux, 2001][kouba-heroux-2001]). Zaman da ister: fazın ambiguity'leri burada tam sayı değildir (ya da ancak ek ürünlerle tam sayı olur, [19. bölüm](19-ppp-ar.md)) ve
filtrenin onları öğrenmesi zaman alır. Bu *yakınsamayı* (convergence) anlamak bölümün ikinci amacıdır.

## 15.2 Gözlem modeli

Kodun ve fazın ionosphere-free kombinasyonlarını kuruyoruz ([8. bölüm](08-observation-equations.md)):

```math
P_{IF}=\alpha P_1+\beta P_2,\qquad L_{IF}=\alpha L_1+\beta L_2,\qquad \alpha=\frac{f_1^2}{f_1^2-f_2^2},\quad \beta=-\frac{f_2^2}{f_1^2-f_2^2}. \tag{15.1}
```

$\alpha+\beta=1$ olduğu için iki frekansta eşit olan her şey olduğu gibi kalır. $\alpha\mu_1+\beta\mu_2=0$ olduğu için de iyonosfer (birinci mertebeden etkisi) kaybolur. GPS L1 ve L2 için $\alpha=2.546$ ve $\beta=-1.546$ olur. Gözlem denklemleri şöyledir:

```math
\begin{aligned}
P_{IF}^s&=\rho^s+c\,dt_r-c\,dt^s+T^s+\varepsilon_P,\\
L_{IF}^s&=\rho^s+c\,dt_r-c\,dt^s+T^s+\lambda_{NL}\,\omega^s+A^s+\varepsilon_L .
\end{aligned} \tag{15.2}
```

Bu satırlarda gizli olanlar üzerine üç açıklama:

**Saat, kod bias'larını içerir.** Alıcı, kodu $b_{IF}=\alpha b_{r,1}+\beta b_{r,2}$ kadar geciktirir. Bu gecikme bütün uydularda aynıdır ve saatten ayırt edilemez; bu yüzden ikisinin toplamına $c dt_r$ diyoruz.
Uyduların kod bias'ları ise her uyduda farklıdır. Bunlar ürünlerin bir parçasıdır: bir saat ürünü belirli kod sinyallerine aittir, GPS'te P(Y) kodları `C1W` ve `C2W` ile kurulan ionosphere-free kombinasyona ([Kouba, 2015][kouba-2015]). Başka kodları ölçen,
onları yayımlanmış bias'larla düzeltmek zorundadır.

**Ambiguity tam sayı değildir.** $A=\alpha (\lambda_1N_1+\beta_1)+\beta (\lambda_2N_2+\beta_2)$ ifadesinden saatin içindeki kod bias'ını çıkarınca görürüz ki $A$, iki tam sayının reel çarpanlarla kurulmuş bir kombinasyonudur; buna faz bias'ları eklenir, kod bias'ları çıkarılır. (İndisli $\beta_1$ ve $\beta_2$ kitabın gösterimindeki faz bias'larıdır, indissiz $\beta$ ise (15.1) denklemindeki çarpandır.)
Onu metre biriminde reel bir sayı olarak kestiririz. Alıcı uyduyu cycle slip olmadan izlediği sürece ambiguity sabittir.

**Wind-up narrow-lane dalga boyuyla girer.** Antenin bir tam dönüşü iki fazı da bir çevrim (cycle), yani metre olarak $\lambda_1$ ve $\lambda_2$ kadar değiştirir. Kombinasyonda bundan şu çıkar:

```math
\alpha\lambda_1+\beta\lambda_2=\frac{f_1^2\,(c/f_1)-f_2^2\,(c/f_2)}{f_1^2-f_2^2}=\frac{c\,(f_1-f_2)}{(f_1-f_2)(f_1+f_2)}=\frac{c}{f_1+f_2}=\lambda_{NL}=10.7\ \text{cm}. \tag{15.3}
```

Gürültü, tek frekanstakinin $\sqrt{\alpha^2+\beta^2}=2.98$ katıdır. Yazılım bir kod ölçüsü için 0.3 m, bir faz ölçüsü için 3 mm varsayar ve bunları yükseklik açısına göre $\sqrt{1+1/\sin^2E}$ ile çarpar. Zenitte ionosphere-free kod için
$0.3\cdot2.98\cdot\sqrt2=1.3$ m, faz için 1.3 cm bulunur; 10° yükseklik açısında bunlar 5.2 m ve 5.2 cm olur. Kod ile faz arasındaki 100'e 1 oranı, bundan sonra göreceğimiz her şeyi belirler.

## 15.3 Düzeltmeler, uygulandıkları sırayla

Listenin tamamı aşağıdadır. Sıra, yazılımdaki sıradır. Adımların çoğu kendinden öncekilerin sonuçlarına gerek duyar.

| | adım | büyüklük | bölüm |
|---|---|---|---|
| 1 | alıcı saatindeki atlamaları onarmak, cycle slip'leri bulmak, kısa arkları atmak | | [14](14-data-quality.md) |
| 2 | uydunun bias'larını koddan (ve fazdan) çıkarmak | kod: birkaç metreye kadar | [8](08-observation-equations.md) |
| 3 | ionosphere-free kombinasyonlar | metrelerden onlarca metreye kadar bir etkiyi giderir | [8](08-observation-equations.md), [10](10-ionosphere.md) |
| 4 | sinyalin gönderilme anı, kod ölçüsünden, (13.9) | 0.07 s | [13](13-single-point-positioning.md) |
| 5 | uydunun konumu, 5 ya da 15 dakikalık değerler arasında enterpolasyonla | | [7](07-orbits.md) |
| 6 | uydunun saati, 30 s aralıklı değerler arasında enterpolasyonla | 300 km'ye kadar | [7](07-orbits.md) |
| 7 | periyodik göreli saat terimi $-2 \mathbf r\cdot\mathbf v/c^2$ | yaklaşık 15 m'ye kadar | [7](07-orbits.md) |
| 8 | istasyonun yer değiştirmesi: katı Yer gelgiti, kutup gelgiti, okyanus yüklemesi | 30 cm, 2 cm, birkaç cm | [12](12-tides.md) |
| 9 | nokta işaretinden (marker) anten referans noktasına geçiş (dosya başlığındaki yükseklik ve ofsetler) | desimetrelerden metrelere kadar | [11](11-antennas.md) |
| 10 | sinyalin yolculuğu sırasında Dünya'nın dönmesi | 40 m'ye kadar | [8](08-observation-equations.md) |
| 11 | ikinci mertebeden iyonosfer etkisi (istenirse) | en çok 1 ila 2 cm | [10](10-ionosphere.md) |
| 12 | Dünya'nın çekim alanındaki gecikme (Shapiro) | 1 ile 2 cm arası | [8](08-observation-equations.md) |
| 13 | uydunun anteni: duruş, ofset, yöne bağlı değişimler | 3 m'ye kadar, bunun birkaç cm'si zamanla değişir | [11](11-antennas.md) |
| 14 | alıcının anteni: ofset, yöne bağlı değişimler | 5 ile 15 cm arası | [11](11-antennas.md) |
| 15 | BeiDou-2 uydularının kod değişimleri | tek frekansta yaklaşık 1 m, ionosphere-free kodda 3 m | 15.10 kısmı |
| 16 | yükseklik açısından ağırlıklar | | [13](13-single-point-positioning.md) |
| 17 | fazın wind-up'ı | 10 cm'ye kadar, yalnız fazda | [11](11-antennas.md) |
| 18 | troposferin hidrostatik gecikmesi ve önsel (a priori) gradyanları | zenitte 2.3 m, yükseklik açısı sınırına yakın 11 ile 18 m arası | [9](09-troposphere.md) |

Bu adımlardan sonra geriye kalan kestirilir: konum, alıcı saati, ıslak gecikme, gradyanlar, ambiguity'ler.

Tek bir adımdaki hata nadiren bir hata iletisiyle kendini belli eder. Çözüm yalnızca biraz yanlış bir yere yakınsar. Bu yüzden sayılara bir kez bakmaya değer. ZIMM istasyonunun üç saatlik gerçek verisini ve
CODE'un ürünlerini ([Dach vd., 2026][dach-2026]) alıp tek bir epokta bütün uyduların düzeltmelerini hesaplıyoruz.

```python
import numpy as np
from pygnsslab import gtime, io, pipeline
from pygnsslab.coords import azimuth_elevation, ecef_to_geodetic
from pygnsslab.models import satellite as satmod, tides
from pygnsslab.models.troposphere import model_delay
from pygnsslab.models.vmf3 import VMF3Grid
from pygnsslab.orbits.sunmoon import sun_moon_ecef
from pygnsslab.positioning.observables import select_signals

C, d = 299792458.0, "tests/data/"
cod = d + "COD0OPSFIN_20241000000_"
prod = pipeline.load_products(cod + "ORB_sample.SP3.gz", cod + "CLK_sample.CLK.gz", d + "igs20_sample.atx.gz", cod + "OSB_GPS_sample.BIA.gz",
                              cod + "01D_01D_ERP.ERP.gz", cod + "ATT_sample.OBX.gz", d + "igs20_2309_satellites_sample.atx.gz")
vmf3 = VMF3Grid.read([d + "V3GR_20240409.H00_sample.gz", d + "V3GR_20240409.H06_sample.gz"], d + "orography_ell_1x1_sample.txt.gz")
obs = io.read_rinex_obs(d + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
known = np.array([4331296.7974, 567556.2244, 4633134.1571])                  # coordinates of the CODE network solution of the day

sig = select_signals(obs, "G", require_phase=True)
f1, f2 = sig.freq[0]
comb = np.array([f1**2, -f2**2]) / (f1**2 - f2**2)                            # alpha, beta
k = 120                                                                       # 01:00
t, ok = obs.epochs[k], np.isfinite(sig.code[k]).all(axis=1)
names = [str(s) for s in sig.sats[ok]]
bias = np.array([[prod.bias.find_code_osb(s, c, t)[0] for c in codes] for s, codes in zip(names, sig.code_names[ok])]) @ comb
P = sig.code[k, ok] @ comb - bias                                             # steps 2 and 3
dt0 = prod.ephemeris.state(names, t, -P / C)[1]                               # step 4
xs, dts, vs = prod.ephemeris.state(names, t, -P / C - dt0, velocity=True)     # steps 5 to 7
relativity = -2 * np.sum(xs * (vs + np.cross([0, 0, 7.2921151467e-5], xs)), axis=1) / C
xp, yp, ut1, _ = prod.erp.at(t)
sun, moon = sun_moon_ecef(t, ut1)
tide = tides.solid_earth_tide(known, sun, moon, float(gtime.gmst(t, ut1)), t=t) + tides.pole_tide(known, t, xp, yp)      # step 8
xr = known + tide                                                             # the antenna of ZIMM stands on the marker: step 9 is zero
xe = satmod.sagnac_rotate(xs, np.linalg.norm(xs - xr, axis=1) / C)            # step 10
rho = np.linalg.norm(xe - xr, axis=1)
u = (xe - xr) / rho[:, None]
az, el = azimuth_elevation(xr, xe)
shapiro = satmod.shapiro_delay(xr, xe)                                        # step 12
body = np.stack(prod.attitude.axes(names, t), axis=2)                         # axes of the satellites as columns
nadir, bands = satmod.nadir_angle(xr, xe), ("G01", "G02")
sat_ant, rcv_ant = np.zeros(len(names)), np.zeros(len(names))
receiver = prod.antex.receiver(obs.header.antenna_type)
sky = np.column_stack([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])     # north, east, up
for q, band in zip(comb, bands):
    for i, s in enumerate(names):                                             # step 13
        antenna = prod.antex.satellite(s, t)
        sat_ant[i] += q * (u[i] @ body[i] @ antenna.pco(band) + antenna.pcv(band, nadir[i]))
    rcv_ant += q * (receiver.pcv(band, np.pi / 2 - el, az) - sky @ receiver.pco(band))     # step 14
windup = satmod.phase_windup(xr, xe, body[:, :, 0], body[:, :, 1]) * C / (f1 + f2)         # step 17
lat, lon, h = (float(v) for v in ecef_to_geodetic(xr))
trop = model_delay(vmf3, t, lat, lon, h, el, az)                              # step 18
print("sat  elev  sat clock  relativ. code bias  Earth rot. Shapiro sat ant  rcv ant    tide  wind-up  hydrost.   wet")
for i, s in enumerate(names):
    print(f"{s}{np.degrees(el[i]):6.0f}{-C * dts[i]:11.0f}{-relativity[i]:10.2f}{bias[i]:10.2f}{rho[i] - np.linalg.norm(xs - xr, axis=1)[i]:12.2f}"
          f"{shapiro[i]:8.3f}{sat_ant[i]:8.3f}{rcv_ant[i]:9.3f}{-(u @ tide)[i]:8.3f}{windup[i]:9.3f}{trop.mh[i] * trop.zhd:10.2f}{trop.mw[i] * trop.zwd:7.2f}")
```

```text
sat  elev  sat clock  relativ. code bias  Earth rot. Shapiro sat ant  rcv ant    tide  wind-up  hydrost.   wet
G05    50      50501      2.11     -0.76       12.56   0.014  -0.743   -0.050   0.023   -0.003      2.71   0.14
G07    55      30895     -5.79     -0.12      -11.32   0.014  -0.760   -0.052   0.051   -0.009      2.53   0.13
G09    22     -46062      1.10      0.22      -23.05   0.016  -1.366   -0.028   0.031   -0.012      5.46   0.28
G11    19     189198     -0.45     -0.43       15.53   0.016  -1.912   -0.016  -0.055    0.016      6.34   0.32
G13    36    -192215     -0.49     -0.32       18.80   0.015  -1.263   -0.040   0.001    0.001      3.53   0.18
G14    26    -111387      0.65     -0.36      -10.75   0.016  -1.889   -0.030  -0.028   -0.021      4.71   0.24
G20    66    -114187     -2.44      1.65        7.31   0.013  -1.252   -0.052  -0.002   -0.005      2.26   0.11
G22    10       -997      6.69      0.71       -6.28   0.017  -0.910   -0.001  -0.050   -0.029     11.28   0.58
G30    83     122312     -1.64      0.49       -1.41   0.013  -1.463   -0.049   0.018   -0.009      2.08   0.11
```

Bütün sayılar metredir ve uzaklığa eklenir (kod bias'ı ise ölçüden çıkarılır). İki sütun başka büyüklüklerin içindedir: göreli terim zaten uydu saatinin, Dünya'nın dönmesi de uzaklığın içindedir. Yükseklik açısı derece birimindedir. Tabloyu yavaş yavaş okuyun:

* Uydu saatlerinin etkisi 190 km'ye varır. Saati üründe bulunmayan bir uydu işe yaramaz.
* Göreli terim, yörüngenin hafif eliptik olmasından doğar. Yayımlanan saatler bu terimi içermez ([Kouba, 2015][kouba-2015]).
* Uydunun anteni bize, yörüngenin tarif ettiği kütle merkezinden 0.7 ile 1.9 m arasında daha yakındır. Bunun büyük bölümü her doğrultuda aynıdır ve saatin içinde kaybolur.
  Önemli olan, uydudan uyduya farklı olan ve yörünge boyunca değişen kısımdır.
* Gelgit bu gece istasyonu 7 cm hareket ettiriyor; bu hareket farklı doğrultularda farklı işaretlerle görünür.
* Hidrostatik gecikme zenit yakınındaki 2.1 m'den 10° yükseklik açısındaki 11 m'ye çıkar. Mapping fonksiyonundaki binde birlik bir hata orada 1 cm eder.

Liste eksiksizse, alıcı saat hatası dışında ölçüler ile model uyuşmalıdır:

```python
model = rho - C * dts + shapiro + sat_ant + rcv_ant + trop.total
r = P - model
print("receiver clock", round(np.median(r), 2), "m;  code minus model minus clock [m]:", np.round(r - np.median(r), 2))
```

```text
receiver clock -7.4 m;  code minus model minus clock [m]: [ 0.11 -1.11  0.    0.16 -1.37  0.24 -0.48  0.74 -0.45]
```

Farklar, ionosphere-free kodun gürültüsü ve multipath'idir. Az önce yüzlerce kilometre olan her şey yaklaşık bir metreye kadar açıklanmış oldu; fazı da katınca milimetrelere ineceğiz.

Her bir düzeltme son konum için ne kadar önemlidir? Yazılımın hesap motorunda her biri için ayrı bir anahtar vardır. Hesabı üç saatlik statik veriyle, dakikada bir epokla yapıyoruz ve her seferinde düzeltmelerden birini kapatıyoruz:

```python
from pygnsslab.positioning.ppp import PPPConfig, ppp

minute = obs.select(interval=60)
def run(data=minute, **options):
    return ppp(data, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=PPPConfig(**options), troposphere=vmf3, attitude=prod.attitude)

full = run()
print("complete model minus known coordinates, E N U [mm]:", np.round(1e3 * full.enu(known)[-1]))
for name, option in (("solid Earth tide", "solid_tides"), ("pole tide", "pole_tide"), ("phase wind-up", "windup"),
                     ("satellite antenna", "satellite_antenna"), ("receiver antenna", "receiver_antenna")):
    s = run(**{option: False})
    print(f"without {name:18s} position changes by E N U {np.round(1e3 * (s.enu(known)[-1] - full.enu(known)[-1]))} mm")
```

```text
complete model minus known coordinates, E N U [mm]: [-6.  0. 10.]
without solid Earth tide   position changes by E N U [-19. -65. -41.] mm
without pole tide          position changes by E N U [-0. -0.  3.] mm
without phase wind-up      position changes by E N U [ 17. -10.  -7.] mm
without satellite antenna  position changes by E N U [-59. -22.  90.] mm
without receiver antenna   position changes by E N U [-7.  5. 13.] mm
```

Üç saat sonra tam model, CODE'un dünya çapında bir ağın bütün bir günlük verisinden bulduğu koordinatlardan bir santimetre uzaktadır. Uydu anteni modellenmezse yükseklik 9 cm, gelgit hesaba katılmazsa
kuzey bileşeni 6 cm kayar. Düzeltmelerin her biri gereklidir.

## 15.4 Bilinmeyenler ve nasıl değişebilecekleri

[5. bölümdeki](05-kalman-filter.md) filtre, her bilinmeyen için belirsizliğiyle birlikte bir başlangıç değeri ve bir epoktan ötekine nasıl değişebileceğini söyleyen bir kural, yani *süreç gürültüsü* ister. Yoğunluğu $q$ (birimi m/√s) olan bir *random walk*'ta
varyans $\Delta t$ süresinde $q^2\Delta t$ kadar büyür.

| bilinmeyen | kural | başlangıç σ'sı | sayıların anlamı |
|---|---|---|---|
| konum, statik | sabit | 100 m | koddan gelen başlangıç değerine güvenilmez |
| konum, kinematik | her epokta yeni (ya da random walk) | 100 m | hareket hakkında hiçbir varsayım yapılmaz |
| alıcı saati | her epokta yeni | 100 m | kuvars saat milimetre düzeyinde öngörülemez |
| sistemler arası bias | random walk, $10^{-3}$ m/√s | 100 m | bir saatte 6 cm, bir günde 29 cm |
| zenit ıslak gecikmesi | random walk, $10^{-4}$ m/√s | 0.3 m | bir saatte 6 mm, bir günde 29 mm |
| gradyanlar (yalnız statik) | random walk, $10^{-5}$ m/√s | 1 cm | bir saatte 0.6 mm, bir günde 3 mm |
| ambiguity | sabit, cycle slip'ten sonra yeni | 60 m | başlangıçta hiçbir şey bilinmez |

Birkaç açıklama:

**Saat.** "Her epokta yeni" demek, $\mathbf Q$ matrisinde saatin satır ve sütununu sıfıra, varyansını da $100^2$ m² değerine getirmektir. Matematiksel olarak bu, her epokta uydular arasında fark alarak saati yok etmekle aynıdır. Filtre
bunu fark almadan yapar ve bütün korelasyonlar doğru kalır.

**Islak gecikme.** Hava yavaş değişir. Bir cephe geçerken ıslak gecikme saatte birkaç santimetre, sakin bir günde ise milimetreler kadar değişir. $10^{-4}$ m/√s, yani 6 mm/√h değeri bir uzlaşmadır ([Kouba, 2015][kouba-2015], 2 ile 5 mm/√h arasını verir): daha büyük değerler gürültüyü yüksekliğe geçirir, daha küçükleri gerçek
değişimleri bastırır. Islak gecikme, hidrostatik gecikmedeki hatalar da içinde olmak üzere $1/\sin E$ gibi davranan her şeyi üstlenir.

**Kinematik konum.** Güncellemeden önce konum yalnız aynı epokun kodundan hesaplanır. Bu, yalnızca çevresinde doğrusallaştırma yaptığımız noktadır. $\sigma=100$ m ile sonuca etkisi olmaz. Önceki epoklar yeni konuma
yalnız ambiguity'ler, ıslak gecikme ve sistemler arası bias'lar üzerinden girer.

Bütün bunlar, kod konumu gerçekten 100 m'ye kadar verdiği sürece doğrudur. Dört uydu öyle durabilir ki kod bunu veremez. O zaman bakış doğrultuları neredeyse bir koninin üzerinde bulunur, matris tekil hâle
gelir ve PDOP birkaç dakikalığına yüzlere, binlere çıkar. Böyle bir durumu BREW istasyonunda yalnız BeiDou ile gördük: PDOP 7038, epokun konumu 5 km yanlış. Filtre 100 m'ye inandı ve standart sapmayı
70 m olarak bildirdi. Gerçek konumdan çok uzakta doğrusallaştırılan denklemler, sonraki çeyrek saat boyunca troposferi ve ambiguity'leri de bozdu. Bu yüzden yazılım önce kod konumunun standart sapmasını
($\sigma_0\sqrt{G_{EE}+G_{NN}+G_{UU}}$) hesaplar ve bu değer 100 m'yi aşarsa epoku atlar. 1 m kod gürültüsüyle bu, PDOP'un 100 olması demektir. Ambiguity'ler bu boşluktan sağ çıkar ve bir sonraki iyi epok önceki kadar doğru olur.

**Ambiguity'ler.** İlk değer, ilk faz ölçüsünü modele tam uyduran değerdir: $A_0=L_{IF}-(\text{şimdiki değerlerle model})$. Belirsizliği 60 m alınır; bu yüzden yeni bir arkın ilk faz ölçüsünün konuma etkisi olmaz, yalnız ambiguity'yi belirler. İkinci epoktan
başlayarak faz bilgi taşır.

Her cycle slip, her veri boşluğu ve her yeni uydu yeni bir ambiguity demektir. Örneğin bir köprünün altında bütün uydularda kilit aynı anda kaybedilirse bütün ambiguity'ler, onlarla birlikte de yakınsama yeniden başlar.

## 15.5 Tasarım matrisi, satır satır

Dört GPS ve iki Galileo uydusu olan bir epoku yazalım. Durum vektörü şöyledir:

```math
\mathbf x=\bigl(\delta\mathbf r,\ c\,dt_r,\ \text{ISB}_E,\ Z_w,\ A^1,\dots,A^6\bigr)^\top . \tag{15.4}
```

$c dt_r$ saati GPS'e aittir; Galileo'da buna ek olarak $\text{ISB}_E$ bias'ı vardır. (15.2) denklemlerinin türevleri şöyledir:

```math
\frac{\partial P^s}{\partial\,\delta\mathbf r}=-\mathbf u^s,\quad \frac{\partial P^s}{\partial(c\,dt_r)}=1,\quad
\frac{\partial P^s}{\partial\,\text{ISB}_E}=\begin{cases}1&\text{Galileo}\\0&\text{GPS}\end{cases},\quad
\frac{\partial P^s}{\partial Z_w}=m_w(E^s), \tag{15.5}
```

Faz için türevler aynıdır; fazda ayrıca $\partial L^s/\partial A^s=1$ vardır. Troposfer gradyanlarıyla iki sütun daha eklenir: $m_g(E)\cos\alpha$ ve $m_g(E)\sin\alpha$ ([9. bölüm](09-troposphere.md)).

```python
E = np.radians([75.0, 40.0, 25.0, 12.0, 55.0, 18.0])                          # elevations: four GPS, two Galileo
a = np.radians([20.0, 110.0, 230.0, 310.0, 170.0, 60.0])                      # azimuths
gal = np.array([0, 0, 0, 0, 1, 1.0])
n = len(E)
direction = np.column_stack([np.cos(E) * np.sin(a), np.cos(E) * np.cos(a), np.sin(E)])
common = np.column_stack([-direction, np.ones(n), gal, 1 / np.sin(E)])
A = np.vstack([np.hstack([common, np.zeros((n, n))]), np.hstack([common, np.eye(n)])])
print("              E     N     U  clock  ISB    Zw |  A1 ... A6")
for i in range(2 * n):
    print(f"{'code ' if i < n else 'phase'} {'G' if gal[i % n] == 0 else 'E'}{i % n + 1}   " + "".join(f"{v:6.2f}" for v in A[i, :6]) + " | " + "".join(f"{int(v):2d}" for v in A[i, 6:]))
print("rows, columns, rank:", *A.shape, np.linalg.matrix_rank(A), "   rank of the code rows alone:", np.linalg.matrix_rank(A[:n, :6]))
```

```text
              E     N     U  clock  ISB    Zw |  A1 ... A6
code  G1    -0.09 -0.24 -0.97  1.00  0.00  1.04 |  0 0 0 0 0 0
code  G2    -0.72  0.26 -0.64  1.00  0.00  1.56 |  0 0 0 0 0 0
code  G3     0.69  0.58 -0.42  1.00  0.00  2.37 |  0 0 0 0 0 0
code  G4     0.75 -0.63 -0.21  1.00  0.00  4.81 |  0 0 0 0 0 0
code  E5    -0.10  0.56 -0.82  1.00  1.00  1.22 |  0 0 0 0 0 0
code  E6    -0.82 -0.48 -0.31  1.00  1.00  3.24 |  0 0 0 0 0 0
phase G1    -0.09 -0.24 -0.97  1.00  0.00  1.04 |  1 0 0 0 0 0
phase G2    -0.72  0.26 -0.64  1.00  0.00  1.56 |  0 1 0 0 0 0
phase G3     0.69  0.58 -0.42  1.00  0.00  2.37 |  0 0 1 0 0 0
phase G4     0.75 -0.63 -0.21  1.00  0.00  4.81 |  0 0 0 1 0 0
phase E5    -0.10  0.56 -0.82  1.00  1.00  1.22 |  0 0 0 0 1 0
phase E6    -0.82 -0.48 -0.31  1.00  1.00  3.24 |  0 0 0 0 0 1
rows, columns, rank: 12 12 12    rank of the code rows alone: 6
```

Tek epokta 12 ölçümüz ve 12 bilinmeyenimiz var. Bilinmeyenlerin altısı, yani ambiguity'ler, yalnız birer faz satırında geçer. Demek ki altı faz ölçüsü yalnızca altı ambiguity'yi belirler; öteki altı bilinmeyen
altı koddan gelmek zorundadır. **İlk epokta PPP, ionosphere-free kodla yapılan tek noktadan konum belirlemeden başka bir şey değildir.** Faz ancak uydular yer değiştirdikten sonra yardım etmeye başlar.

Güncellemenin kendisi genişletilmiş Kalman filtresinin güncellemesidir: doğrusal olmayan tam modelden öngörülen ölçüler, farklar $\mathbf z$, kazanç $\mathbf K=\mathbf Q\mathbf A^\top(\mathbf A\mathbf Q\mathbf A^\top+\mathbf R)^{-1}$, yeni durum ve kovaryans. Bunda PPP'ye
özgü bir şey yoktur. Özel olan ne varsa modeldedir.

## 15.6 Çözüm neden yavaş yakınsar

### Faz neyi bilir

Faz, uzaklığın değişimini milimetre hassasiyetle ölçer ama uzaklığın kendisini ölçmez. Statik bir alıcı alalım ve bir an için saatin ve troposferin bilindiğini varsayalım. Gerçek konum, varsayılan konum artı $\boldsymbol\delta$ olsun. Kestirilen bir $A$ ambiguity'si çıkarıldıktan sonra bir uydunun
$t$ anındaki ölçülen eksi hesaplanan fazı şudur:

```math
v(t)=-\mathbf u(t)\cdot\boldsymbol\delta-A . \tag{15.6}
```

İlk epokta ambiguity $A=-\mathbf u(0)\cdot\boldsymbol\delta$ değerini alır ve residual sıfır olur: konumun hatası ambiguity'nin içinde saklanır. Daha sonra residual şöyledir:

```math
v(t)=-\bigl[\mathbf u(t)-\mathbf u(0)\bigr]\cdot\boldsymbol\delta . \tag{15.7}
```

**Konumun hatasını yalnız uyduya giden doğrultunun değişimi açığa çıkarır.** Bir uydu gökyüzünde dakikada yaklaşık yarım derece ilerler. On dakika sonra doğrultu 5°, yani 0.09 rad değişmiştir. Konumdaki 10 cm'lik bir hata o zaman residual'da 9 mm olarak görünür;
bu da ionosphere-free fazın gürültüsü kadardır. Bir saat sonra değişim 30°, yani 0.5 rad olur ve 2 cm'lik hata 1 cm olarak görünür.

Buradan yakınsama için bir yasa çıkar. Bilgi, yani varyansın tersi, bütün epoklar üzerinden bir toplamdır: doğrultu değişiminin karesi bölü gürültünün varyansı. Değişim $t$ gibi, karesi $t^2$ gibi, epoklar üzerinden toplamı da $t^3$ gibi büyür:

```math
\frac1{\sigma^2_{\text{pos}}}\propto\sum_{t_i\le t}\frac{\lVert\mathbf u(t_i)-\mathbf u(0)\rVert^2}{\sigma_L^2}\propto t^3
\quad\Rightarrow\quad \sigma_{\text{pos}}\propto t^{-3/2}. \tag{15.8}
```

Yalnız kodun ortalamasını almak ancak $t^{-1/2}$ verirdi. Her iki durumda da daha sık ölçü almak umulandan az yarar sağlar: epok sayısını artırır ama geometriyi değiştirmez, üstelik komşu epokların hataları bağımsız değildir.

### Sayısal bir deney

Filtrenin kovaryans matrisi ölçülen değerlere bağlı değildir. Bu yüzden yakınsamayı veri olmadan, yalnız uydularla, tasarım matrisiyle ve gürültüyle inceleyebiliriz. Aşağıdaki fonksiyon, tek uydu sistemi kullanan statik bir istasyon için 15.4 kısmındaki tabloyu izler.

```python
def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    """Earth-fixed positions (n, 3) [m] of satellites in circular orbits at time t [s]."""
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - 7.2921151467e-5 * t
    v = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(v) - np.sin(node) * np.sin(v) * np.cos(inc),
                                np.sin(node) * np.cos(v) + np.cos(node) * np.sin(v) * np.cos(inc), np.sin(v) * np.sin(inc)])

def station(lat, lon, radius=6371e3):
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return radius * np.array([cl * co, cl * so, sl]), np.array([[-so, co, 0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])

def directions(t, place):
    d = (satellites(t) - place[0]) @ place[1].T
    return d / np.linalg.norm(d, axis=1)[:, None]

def converge(start, epochs, place, step=30.0, phase=True, frozen=False, known_ambiguities=False):
    """Standard deviations of E, N, U [m] after every epoch, and the last covariance matrix."""
    Q = np.diag([100.0**2] * 4 + [0.3**2] + [1e-12 if known_ambiguities else 60.0**2] * 24)
    out = []
    for k in range(epochs):
        u = directions(start + (0 if frozen else k * step), place)
        s = np.where(u[:, 2] > np.sin(np.radians(7.0)))[0]
        m, se = len(s), u[s, 2]
        Q[4, 4] += 1e-4**2 * step                                             # wet delay: random walk
        Q[3, :] = Q[:, 3] = 0.0                                               # clock: new at every epoch
        Q[3, 3] = 100.0**2
        A = np.zeros((2 * m, 29))
        A[:, :5] = np.tile(np.column_stack([-u[s], np.ones(m), 1 / se]), (2, 1))
        A[m + np.arange(m), 5 + s] = 1.0
        scale = 2.98 * np.sqrt(1 + 1 / se**2)
        R = np.concatenate([(0.3 * scale)**2, (0.003 * scale if phase else 1e6 * scale)**2])
        K = np.linalg.solve(A @ Q @ A.T + np.diag(R), A @ Q).T
        Q = Q - K @ A @ Q
        Q = 0.5 * (Q + Q.T)
        out.append(np.sqrt(np.diag(Q)[:3]))
    return np.array(out), Q

place = station(np.radians(47.0), np.radians(8.0))
starts = np.arange(0, 86164, 7200)
def mean_sigma(epochs, **options):
    return np.sqrt(np.mean([converge(s, epochs, place, **options)[0]**2 for s in starts], axis=0))

print("standard deviation E / N / U [cm], mean of 12 start times")
print("minutes       code and phase           code alone      satellites standing still    ambiguities known")
cases = [mean_sigma(241), mean_sigma(241, phase=False), mean_sigma(241, frozen=True), mean_sigma(241, known_ambiguities=True)]
for minutes in (0, 10, 20, 30, 60, 120):
    print(f"{minutes:5d}   " + "   ".join("{:7.1f}{:7.1f}{:7.1f}".format(*(100 * c[2 * minutes])) for c in cases))
```

```text
standard deviation E / N / U [cm], mean of 12 start times
minutes       code and phase           code alone      satellites standing still    ambiguities known
    0     128.7  177.5  309.3     128.8  177.7  309.5     128.7  177.5  309.3       1.5    2.5   15.1
   10      16.0   10.8   33.2      28.3   39.4   96.5      28.3   39.8   98.3       0.3    0.5    3.5
   20       7.1    4.3   13.6      20.3   28.3   81.2      20.4   29.0   82.7       0.2    0.3    1.8
   30       4.4    2.4    6.8      16.8   23.2   73.4      16.8   24.1   74.7       0.2    0.3    1.3
   60       1.8    0.8    1.9      12.2   16.8   57.4      12.0   17.6   62.4       0.1    0.2    0.7
  120       0.7    0.3    0.7       8.4   11.7   41.2       8.6   12.8   51.6       0.1    0.1    0.5
```

![Statik bir istasyonda doğu, kuzey ve yukarı bileşenlerinin standart sapmalarının zamanla değişimi: kod ve faz birlikte, yalnız kod ve bilinen ambiguity'ler](figures/ch15-convergence.svg)

*47° kuzey enleminde tek uydu sistemiyle (24 uydu) yapılan statik PPP'nin simüle edilmiş kovaryansı, gün içindeki başlangıç zamanları üzerinden ortalama. Her iki eksen de logaritmiktir. Noktalı çizgi $t^{-3/2}$ ile düşer.*

Dört ders:

1. **Başlangıçta kod ve faz birlikte, yalnız kod kadar kötüdür**: bir metreden fazla.
2. **Uydular hareket etmeseydi faz işe yaramazdı.** Üçüncü durum, yalnız kodla aynıdır. GPS uyduları için bu bir düşünce deneyidir, ama gökyüzünde hareketsiz duran geostasyoner uydular için gerçektir.
3. **Hareketle birlikte yakınsama diktir**, (15.8) denkleminin söylediği gibi $t^{-3/2}$ yasasına yakındır: on dakika sonra 10 ile 30 cm arası, bir saat sonra 1 ile 2 cm arası.
4. **Ambiguity'ler bilinirse yatay konum hemen santimetre düzeyinde iyidir**, yükseklik de dakikalar içinde arkadan gelir. Herkesin onları tam sayılara çözmek istemesinin nedeni budur ([17.](17-integer-ambiguities.md) ve [19.](19-ppp-ar.md) bölümler).

Bunlar formal değerlerdir, yani yalnız kovaryans matrisinden gelir. Gerçekte kodun gürültüsü epoktan epoka bağımsız değildir. Yansımalar dakikalar içinde değişir; bu yüzden on dakikadaki 20 ölçü belki iki ya da üç ölçü yerine geçer. Yörünge ve saat hataları ise hiç gürültü değildir. Gerçek hatalar
formal hatalardan büyüktür, çoğu zaman iki katı ya da daha fazlasıdır; düşen eğri de birkaç saat sonra yatıklaşır.

## 15.7 En kötü bileşen neden doğudur

Yukarıdaki tabloda, faz ağır basmaya başladıktan sonra doğu bileşeni kuzey bileşeninin iki katı belirsizdir. İlk dakikalarda durum farklıdır: hiçbir hareket yönünü kayırmayan kod, kuzey gökyüzündeki boşluk yüzünden *doğuyu* kuzeyden daha iyi belirler. Demek ki neden uyduların hareketinde olmalıdır.

Nereye bakacağımızı (15.7) denklemi söyler: $\mathbf u(t)-\mathbf u(0)$ vektörünün bileşenlerine. Yörüngeler 55° eğiktir ve Dünya onların altında doğuya döner. Uydular bir yıldız gününde Dünya'yı iki kez dolanır; yerden bakıldığında Dünya'nın dönmesi, doğuya doğru hareketlerinin büyük bir bölümünü götürür. Bu yüzden izleri çoğunlukla
kuzey-güney yönünde uzanır. Doğrultular da kuzey bileşeninde doğu bileşeninden daha çok değişir.

İkinci bir etki daha vardır. Saat her epokta kestirilir; bu yüzden değişimin yalnız uydular arasında *farklı* olan kısmı işe yarar. Doğu bileşeninde uyduların hepsi aynı yönde hareket etme eğilimindedir ve bu ortak kısım saate gider.

```python
print("latitude   change of u in one hour, RMS: E     N    after removing the common part: E     N    formal sigma after 1 h [mm]: E    N    U")
for lat in (0.0, 47.0, 65.0):
    p = station(np.radians(lat), 0.1)
    raw, reduced = [], []
    for t0 in range(0, 86164, 900):
        u0, u1 = directions(t0, p), directions(t0 + 3600.0, p)
        both = (u0[:, 2] > 0.12) & (u1[:, 2] > 0.12)
        du = (u1 - u0)[both]
        raw.append(du)
        reduced.append(du - du.mean(axis=0))
    raw, reduced = (np.sqrt(np.mean(np.vstack(v)**2, axis=0)) for v in (raw, reduced))
    sigma = 1e3 * np.sqrt(np.mean([converge(s, 121, p)[0][-1]**2 for s in starts], axis=0))
    print(f"{lat:6.0f}{raw[0]:39.2f}{raw[1]:6.2f}{reduced[0]:37.2f}{reduced[1]:6.2f}{sigma[0]:36.0f}{sigma[1]:5.0f}{sigma[2]:5.0f}")
```

```text
latitude   change of u in one hour, RMS: E     N    after removing the common part: E     N    formal sigma after 1 h [mm]: E    N    U
     0                                   0.22  0.37                                 0.15  0.36                                  20    6   23
    47                                   0.22  0.33                                 0.18  0.33                                  18    8   19
    65                                   0.25  0.28                                 0.23  0.28                                  16    9   17
```

![Uyduların bir saat boyunca gökyüzündeki izleri; çoğu kuzeyden güneye uzanır](figures/ch15-tracks.svg)

*47° kuzey enleminde gökyüzü: simülasyondaki uyduların günün altı ayrı zamanında bir saatlik hareketi. Oklar $\mathbf u(t)$ vektörünün yatay bileşenleridir. Mavi: değişim kuzey-güney yönünde daha büyük; turuncu: doğu-batı yönünde daha büyük.*

Formal hataların oranı, doğrultu değişimlerinin oranını izler. Etki, izlerin en dik olduğu ekvatorda en güçlüdür, yüksek enlemlerde zayıflar.

Bu etki yalnız formal değil, gerçektir ([Ge vd., 2008][ge-2008]). pygnsslab ile CODE koordinatlarına göre ölçtüğümüzde, GPS ile yapılan 192 adet bir saatlik statik oturumun RMS hatası doğuda 27.2 mm, kuzeyde 10.0 mm ve yükseklikte 25.5 mm çıkar. Ambiguity'ler tam sayılara çözülünce doğu bileşeni kuzey kadar iyidir: 3.6, 4.2 ve
14.2 mm. Tam sayı olan bir ambiguity artık konum hatasını içine alamaz.

## 15.8 Yükseklik, saat, troposfer ve ambiguity

Bazı bilinmeyenler ölçülere benzer biçimde etki eder; filtre onları ancak *izlerindeki* (signature) farklarla ayırır:

* saat: bütün yükseklik açılarında aynı, $1$;
* yükseklik: $-\sin E$;
* ıslak gecikme: $1/\sin E$;
* ambiguity: her uydu için sabit.

![Saatin, yüksekliğin ve ıslak gecikmenin yükseklik açısına göre izleri; 30 ile 90 derece arasında birbirlerinden zor ayırt edilirler](figures/ch15-signatures.svg)

*Bir saat hatasının, bir yükseklik hatasının ve zenit ıslak gecikmesindeki bir hatanın uzaklığa etkisi. Kesikli eğri, saat ve yüksekliğin 30° üzerinde ıslak gecikmeyi taklit eden bir toplamını gösterir: üçünü birbirinden yalnız alçak uydular ayırır.*

30° yükseklik açısının üzerinde $1/\sin E$, neredeyse bir sabit ile $\sin E$'nin bir kombinasyonudur. Yalnız yüksek uyduları kullanan bir alıcı, daha nemli bir atmosferi farklı bir yükseklikten ayırt edemez. Ayrımı, bütün gürültülerine rağmen alçak uydular sağlar. PPP'nin
düşük bir yükseklik açısı sınırı (yazılımda 7°, yalnız kodla yapılan çözümde 10° veya daha fazlası) ile birlikte yükseklik açısına bağlı ağırlıklar kullanmasının nedeni budur.

Zenit gecikmesindeki bir hata yüksekliği ne kadar bozar? Gökyüzüne eşit dağılmış uydular için, filtrenin ağırlıklarını kullanarak $1/\sin E$ fonksiyonunu saat ve yükseklik terimleriyle en iyi biçimde yaklaştırıyoruz (fit):

```python
print("mask   height error per mm of zenith delay   sigma of the height, wet delay estimated : known   correlation height - wet delay")
for mask in (5, 7, 10, 20, 30):
    s = np.linspace(np.sin(np.radians(mask)), 1.0, 20001)                     # even in sin E = even over the sky
    w = 1 / (1 + 1 / s**2)
    A3 = np.column_stack([-s, np.ones_like(s), 1 / s])
    N = (A3 * w[:, None]).T @ A3
    dh = np.linalg.solve(N[:2, :2], N[:2, 2])[0]
    Q3, Q2 = np.linalg.inv(N), np.linalg.inv(N[:2, :2])
    print(f"{mask:3d}{dh:22.1f}{np.sqrt(Q3[0, 0] / Q2[0, 0]):42.1f}{Q3[0, 2] / np.sqrt(Q3[0, 0] * Q3[2, 2]):40.2f}")
```

```text
mask   height error per mm of zenith delay   sigma of the height, wet delay estimated : known   correlation height - wet delay
  5                   3.5                                       1.9                                   -0.84
  7                   3.3                                       2.0                                   -0.87
 10                   3.1                                       2.3                                   -0.90
 20                   2.3                                       3.6                                   -0.96
 30                   1.8                                       5.6                                   -0.98
```

Zenit gecikmesinde modellenmeyen bir milimetre yüksekliği yaklaşık 3 mm kaydırır. "Bir santimetre troposfer, üç santimetre yükseklik eder" kuralı akılda tutulmaya değer. Islak gecikmeyi kestirirsek bias ortadan kalkar; bunun bedeli, 7° sınırıyla yaklaşık iki katına, 30° sınırıyla neredeyse altı
katına çıkan bir yükseklik belirsizliğidir.

Filtredeki korelasyonlar aynı ilişkileri, bu kez ambiguity'lerle birlikte gösterir:

```python
Q = converge(7200, 121, place)[1]
sd = np.sqrt(np.diag(Q))
corr = Q / np.outer(sd, sd)
seen = np.where(directions(7200 + 3600.0, place)[:, 2] > 0.12)[0]
print("after one hour:        E      N      U   clock     Zw")
for name, i in (("height", 2), ("wet delay", 4)):
    print(f"{name:18s}" + "".join(f"{v:7.2f}" for v in corr[i, :5]))
print("clock with the ambiguities:", np.round(corr[3, 5 + seen], 2))
print("sigma of an ambiguity:", np.round(sd[5 + seen], 3), "m;  of the difference of the first two:",
      round(np.sqrt(Q[5 + seen[0], 5 + seen[0]] + Q[5 + seen[1], 5 + seen[1]] - 2 * Q[5 + seen[0], 5 + seen[1]]), 3), "m")
```

```text
after one hour:        E      N      U   clock     Zw
height               0.02  -0.17   1.00   0.28  -0.69
wet delay           -0.27   0.20  -0.69  -0.25   1.00
clock with the ambiguities: [-0.93 -0.89 -0.93 -0.93 -0.93 -0.94 -0.89 -0.94]
sigma of an ambiguity: [0.062 0.065 0.063 0.063 0.065 0.062 0.065 0.064] m;  of the difference of the first two: 0.026 m
```

Saat ile ambiguity'ler arasında negatif işaretli güçlü bir korelasyon vardır. Saate eklenen ve bütün ambiguity'lerden çıkarılan bir sabit hiçbir faz ölçüsünü değiştirmez. Bu sabite yalnız kod karar verir; o yüzden sabit ancak birkaç santimetreye kadar bilinir. Konum için bunun önemi yoktur. Konumun gerek duyduğu, uydular arasındaki
ambiguity *farklarıdır*; bunlar da tek tek ambiguity'lerden çok daha iyi bilinir. [19. bölümdeki](19-ppp-ar.md) tam sayı yöntemleri tam da bu farkları kullanır.

## 15.9 Gerçek veriyle bir hesap

Şimdi ZIMM'in üç saatlik verisini kullanıyoruz. Önce statik olarak, değişik uzunlukta oturumlara bölerek:

```python
def session(first, minutes, **options):
    part = obs.select(start=str(obs.epochs[first]), end=str(obs.epochs[first + 2 * minutes - 1]))
    s = run(part, **options)
    return 1e3 * s.enu(known)[-1]

for minutes in (15, 30, 60, 180):
    e = np.array([session(first, minutes) for first in range(0, 360, 2 * minutes)])
    print(f"{minutes:4d} minutes: {len(e):2d} sessions, RMS E N U [mm]", np.round(np.sqrt(np.mean(e**2, axis=0)), 1))
```

```text
  15 minutes: 12 sessions, RMS E N U [mm] [43.4 20.6 73. ]
  30 minutes:  6 sessions, RMS E N U [mm] [20.7 11.9 31.8]
  60 minutes:  3 sessions, RMS E N U [mm] [16.1  3.  10.4]
 180 minutes:  1 sessions, RMS E N U [mm] [5.6 0.5 9.6]
```

Hatalar kabaca simülasyondaki gibi düşer, formal hatalardan büyüktür ve en kötü yatay bileşen doğudur. Tek bir gecenin bir avuç oturumuyla bulunan bu tür sayılar kesin değildir. 15.11 kısmındaki sayılar ise yüzlerce oturumdan gelir.

Şimdi alıcı hareket ediyormuş gibi davranıyoruz: her epokta yeni bir konum. *İleri filtre*, bir alıcının gerçek zamanda yapabileceğidir. *Smoother* (geriye doğru yumuşatma) ise sonradan geriye doğru çalışır ([Rauch vd., 1965][rauch-1965]; [5. bölüm](05-kalman-filter.md)).

```python
for name, smoothing in (("forward filter", False), ("smoothed", True)):
    s = run(obs, mode="kinematic", smoothing=smoothing)
    first, rest = s.statistics(known)["rms"], s.statistics(known, skip=120)["rms"]
    print(f"{name:15s} RMS E N U, all epochs: {np.round(1e3 * first, 0)} mm    without the first hour: {np.round(1e3 * rest, 0)} mm")
```

```text
forward filter  RMS E N U, all epochs: [92. 33. 81.] mm    without the first hour: [24.  8. 10.] mm
smoothed        RMS E N U, all epochs: [ 5.  6. 14.] mm    without the first hour: [ 3.  5. 10.] mm
```

Smoother yakınsama süresini ortadan kaldırır. Ambiguity bütün ark için tek bir sayıdır. Filtrenin üç saat boyunca onun hakkında öğrendiği, ilk dakika için de geçerlidir ve smoother bunu geriye taşır. Smoothing uygulanan çözümde ilk epoklar ötekiler kadar iyidir. Sonuç hemen gerekmiyorsa smoothing
her zaman doğru seçimdir. Statik çözümde smoother konumu değiştirmez, çünkü son epoktan sonraki sabit konum zaten bütün ölçüleri içerir. Yalnız ıslak gecikmenin ve saatin epok değerlerini iyileştirir.

## 15.10 Uygulamada önemli ayrıntılar

**Sistemler arası bias'lar.** Eklenen her uydu sisteminin, birinci sistemin saatine göre bir bias'ı vardır ([13. bölüm](13-single-point-positioning.md)). Bu bias, ürünlerdeki zaman ölçeklerinin farkını ve alıcıdaki farklı gecikmeleri içerir ve saatler boyunca santimetre düzeyinde sabittir. Bir epokta
birinci sistemin hiç uydusu yoksa saat, bias'ı bilinen başka bir sistemden hesaplanır.

**GLONASS kodu.** GLONASS uyduları farklı frekanslarda yayın yapar ([20. bölüm](20-glonass.md)) ve alıcı her frekansı farklı miktarda, birkaç metreye kadar geciktirir ([Kouba, 2015][kouba-2015], 3. kısım). Bu bias'lar alıcı tipine göre değişir ([Shi vd., 2013][shi-2013]) ve ürünlerde bulunmaz. Yazılım her uydu için bir bias kestirmek yerine GLONASS koduna beş kat standart sapma, yani 25 kat daha az ağırlık verir.
Faz bundan etkilenmez: uydu başına sabit bir bias float ambiguity'nin içinde kaybolur.

**BeiDou-2.** Eski BeiDou uyduları iki istisna gerektirir. Birincisi, bazı ürünler bu uyduların saatlerini BeiDou-3'ünkinden farklı bir kod datumunda verir. Wuhan Üniversitesi'nin rapid ürünlerinde yaklaşık 15 m'lik bir fark bulduk. İki kuşağın ortak kullandığı bir saat bilinmeyeni bu
farkı zorla konuma aktarır. Çaresi, BeiDou-2 için ayrı bir sistemler arası bias'tır. İkincisi, uydular kendi kodlarını bozar: ufuk ile zenit arasında tek frekansta yaklaşık bir metre, ionosphere-free kombinasyonda üç metre ([20. bölüm](20-glonass.md)). Etki bütün alıcılarda aynıdır ve bir tabloyla düzeltilir ([Wanninger ve Beer, 2015][wanninger-beer-2015]). pygnsslab ile bir istasyonda yapılan ölçümde düzeltme,
alçak ve yüksek uyduların kod residual'ları arasındaki farkı neredeyse 3 m'den 0.4 m'ye indirdi. Bu güçlükler yüzünden BeiDou-2, istenmedikçe kullanılmaz.

Bundan genel bir ders çıkar. Saat bilinmeyeni bir varsayımdır: *bu uyduların hepsi tek bir ofseti paylaşır*. Varsayım yanlışsa hiçbir residual testi yardım etmez. Hata her şeye yayılır.

**Filtrede outlier'lar.** Yazılım her güncellemeden sonra kodun ve fazın residual'larına bakar. Residual'ı standart sapmasının dört katından büyük olan ve ayrıca mutlak bir sınırı (kod için 3 m, faz için 3 cm) aşan ölçü şüphelidir. Yalnız en kötüsü ele alınır ve güncelleme, öngörülen durumdan başlanarak yinelenir; bu en çok sekiz kez yapılır:

* kötü bir *kod* ölçüsü o epokta dışarıda bırakılır;
* kötü bir *faz* ölçüsü, dedektörün kaçırdığı bir cycle slip sayılır. Ambiguity'si $\sigma=60$ m ile yeniden başlar.

İkinci kural önemlidir. Faz yalnızca dışarıda bırakılsaydı bir sonraki epokta da aynı ölçüde yanlış olurdu. Yeni bir ambiguity ile uydu, sonraki epoktan başlayarak yeniden işe yarar.

**Bir arkın sonu.** Uydu battığında ambiguity'sinin kinematik çözüme artık bir yararı kalmaz. Statik çözümde ise konum ve troposfer hakkında verdiği bilgi kovaryans matrisinde saklıdır ve kaybolmaz.

## 15.11 Doğruluk

Aşağıdaki sayılar pygnsslab ile ölçülmüştür: sekiz istasyon, 24 saat, CODE ürünleri; statik oturumların son konumunun, ağ çözümünün koordinatlarına göre milimetre cinsinden RMS'i.

| oturum | sistemler | oturum sayısı | float: E | N | U | tam sayı: E | N | U |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 30 dakika | GPS | 384 | 58.6 | 21.1 | 44.7 | 4.9 | 5.3 | 17.9 |
| 30 dakika | GPS+Galileo | 384 | 29.4 | 13.6 | 31.7 | 3.5 | 4.0 | 14.8 |
| 1 saat | GPS | 192 | 27.2 | 10.0 | 25.5 | 3.6 | 4.2 | 14.2 |
| 1 saat | GPS+Galileo | 192 | 17.3 | 7.1 | 19.3 | 3.1 | 3.4 | 13.0 |
| 2 saat | GPS | 96 | 14.0 | 5.3 | 15.0 | 3.1 | 3.3 | 11.8 |
| 2 saat | GPS+Galileo | 96 | 8.3 | 4.5 | 13.2 | 2.7 | 2.9 | 11.1 |
| 24 saat | GPS | 8 | 4.0 | 1.5 | 5.5 | 0.6 | 1.5 | 6.6 |
| 24 saat | GPS+Galileo | 8 | 1.9 | 1.6 | 4.2 | 0.7 | 1.8 | 4.8 |

(Tam sayı sütunları, tam sayıların bulunduğu oturumlara aittir: 30 dakikalık oturumların %88 ve %96'sı, daha uzun oturumların hepsi.)

![Statik PPP'nin ölçülen hatasının oturum uzunluğuna göre değişimi, float ve tam sayı](figures/ch15-session-length.svg)

*Tablonun şekli, yalnız GPS. Float hatalar oturum uzadıkça düşer, ilk saatlerde yaklaşık 1/t gibi. Tam sayı çözümü 30 dakika sonra iyidir ve ondan sonra az şey kazanır.*

Tablonun öğrettikleri:

* 30 dakikadan 2 saate kadar float hatalar, süre her iki katına çıktığında yarıya iner. Formal yasa (15.8) daha fazlasını vaat eder, çünkü gürültüyü bağımsız varsayar.
* Bir gün sonra geriye birkaç milimetre kalır. Bunlar ürünlerden, troposferden, antenlerden ve yer kabuğunun yüklenmesinden gelir, artık ambiguity'lerden değil.
* İkinci bir uydu sistemi en çok kısa oturumlarda yardım eder: aynı anda daha çok uydu, daha çok geometri değişimi.
* Tam sayılar en çok yatay bileşenlere, en başta doğuya yarar. Uzun bir oturumun yüksekliği hiçbir şey kazanmaz. Onun hataları troposferden ve antenlerden gelir.

**Kinematik.** Her epokta yeni bir konum varsa bir epokun uyduları üç koordinatı, saati ve troposferi yalnız faz ölçüleriyle belirlemek zorundadır. pygnsslab ile bütün bir gün boyunca duran istasyonlarda, smoothing uygulanarak, GPS ve Galileo ile ölçülen değerler: verisi kesintisiz
altı istasyonda doğuda 4 ile 8 mm, kuzeyde 4 ile 9 mm, yükseklikte 13 ile 23 mm arası; bütün uydularda kilidi 17 kez kaybeden bir istasyonda ise 45, 23 ve 39 mm. Yalnız ileri filtre ve yalnız GPS ile aynı istasyonlar 65, 43 ve 88 mm verir; bunda başlangıçtan ve her kilit kaybından sonraki yakınsama ağır basar.

**Uydu sistemleri ve sinyaller.** Bütün seçenekler aynı veriyle: dünyanın her yanından on iki istasyon, 2026'nın dört günü, milimetre cinsinden medyan hata, yatay / yukarı, tam sayılarla, Wuhan ürünleriyle
([çalışma](https://github.com/PyGnssLab/pygnsslab/tree/main/studies/accuracy_matrix)):

| | 24 saat | 1 saat | tam sayı bulunan 1 saatlik oturumlar | kinematik, smoothing ile |
|---|---:|---:|---:|---:|
| GPS L1/L2 | 2.1 / 3.0 | 5.2 / 12.7 | %100 | 9.2 / 19.4 |
| GPS L1/L5 | 3.2 / 5.5 | 11.9 / 26.8 | %59 | 19.7 / 41.2 |
| Galileo E1/E5a | 2.7 / 2.2 | 7.0 / 13.7 | %91 | 11.4 / 22.6 |
| BeiDou-3 B1I/B3I | 4.2 / 5.6 | 10.4 / 17.6 | %85 | 14.5 / 25.5 |
| GPS+Galileo | 1.8 / 2.5 | 4.6 / 8.0 | %100 | 8.1 / 15.3 |
| GPS+GLONASS+Galileo+BeiDou-3 | 2.3 / 2.6 | 4.3 / 6.6 | %100 | 7.2 / 13.3 |

Bütün bir gün için ikinci uydu sistemi gerekmez. Bir saat için ve kinematik çözüm için gerekir. L5'in zayıflığı sinyalden değil, onu yayınlayan uyduların sayısından gelir.

| | statik | kinematik |
|---|---|---|
| bilinmeyenler | oturum için tek konum | epok başına üç koordinat |
| bilgiyi epoktan epoka taşıyan | konum, ambiguity'ler, troposfer | ambiguity'ler, troposfer |
| tek bir epoktaki ılımlı gürültü | ortalamada kaybolur | o epokun konumunda kalır |
| tipik sonuç | bir gün sonra milimetreler | yatayda 1 cm, yükseklikte 2 cm |
| en duyarlı olduğu şey | sabit model hataları | cycle slip'ler ve kesintiler |

## 15.12 Koordinatlar ne anlama gelir

**Çerçeve.** Koordinatlar yörüngelerin çerçevesindedir; bu şu anda ITRF2020'nin bir gerçekleştirmesi olan IGS20'dir ([Altamimi vd., 2023a][altamimi-2023a]; [3. bölüm](03-coordinates.md)). Çerçeveyi kullanıcı seçmez. Ürünleri değiştirmek koordinatları da değiştirebilir.

**Epok.** Konum, ölçünün yapıldığı güne aittir. Orta Avrupa'da zemin bu çerçevede yılda yaklaşık 2.5 cm hareket eder ([Altamimi vd., 2023b][altamimi-2023b]). Aynı nokta işaretinin aralarında bir yıl olan iki PPP sonucu bu kadar farklıdır ve ikisi de doğrudur. Bir haritayla ya da ulusal bir sistemdeki koordinatlarla karşılaştırmak için
bir hızla ya da levha hareketi modeliyle dönüşüm yapmak gerekir ([24. bölüm](24-time-series.md)).

**Nokta işareti (marker).** Model, dosya başlığındaki anten yüksekliğini ve ofsetleri kullanır. Bunlar yanlışsa sonuç da aynı miktarda yanlıştır ve residual'larda bunun hiçbir belirtisi görülmez.

**Gelgitler.** Düzeltme, sabit kısmı da içinde olmak üzere gelgit yer değiştirmesinin tamamını kaldırır. Sonuç, ITRF'te olduğu gibi *conventional tide-free* (uzlaşımsal gelgitsiz) bir koordinattır ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm; [12. bölüm](12-tides.md)). Yalnız aynı türden koordinatlarla karşılaştırılmalıdır.

**Yükseklik** elipsoidaldir. Deniz seviyesinden yükseklik için bir jeoit modeli gerekir.

## 15.13 PPP mi, baz mı?

| | PPP | baz ([18. bölüm](18-baselines.md)) |
|---|---|---|
| ikinci alıcı | yok | gerekli, çok uzakta olmamalı |
| koordinatlar | küresel çerçevede, ölçü epokunda | base istasyonuna göre; onun hatası sonuca geçer |
| modeller | eksiksiz: gelgitler, wind-up, antenler, duruş | çoğu etki kısa mesafede birbirini götürür |
| dış ürünler | hassas yörüngeler, saatler, bias'lar | birkaç 10 km için yayın yörüngeleri yeter |
| santimetreye ulaşma süresi | 10 ile 60 dakika arası | kısa bazlarda saniyelerden dakikalara |
| tipik statik doğruluk | saatler sonra milimetreler | kısa bazlarda, birkaç dakika ile bir saat arasında bir sürede milimetreler |
| sinyal kesintileri | yeni bir yakınsamanın başlangıcı | saniyeler içinde yeni ambiguity'ler |

PPP, hiç yoktan ve bir anda santimetre veremez. Ürünlerindeki bir hatayı gideremez, modelinde eksik olan bir etkiyi de bulamaz. Baz ise okyanusun ortasında, referans istasyonu olmayan bir bölgede ya da base istasyonunu da yerinden oynatan bir depremde konum veremez. İki yöntem birbirini tamamlar. Ağ düzeltmeleri ([21. bölüm](21-network-rtk.md))
ikisinin arasında durur.

## 15.14 Ürünler: gecikme süresi ve gün sınırları

En iyi ürünler hemen elde edilemez ([Johnston vd., 2017][johnston-2017]; [Kouba, 2015][kouba-2015]):

| ürün | yaklaşık ne kadar sonra hazır | kullanım |
|---|---|---|
| ultra-rapid, öngörülen yarısı | hemen | gerçek zamanlı; yörüngeler santimetre düzeyinde iyi, öngörülen saatler ancak yaklaşık bir metreye kadar |
| rapid | bir gün | neredeyse final ürünler kadar iyi |
| final | iki hafta | en iyi tutarlılık |

Gerçek zamanlı servisler, yayın yörüngelerine ve saatlerine birkaç saniyede bir düzeltme gönderir. Bunlar bu kitapta ele alınmaz.

Uygulama için üç kural:

* **Bütün ürünleri aynı merkezden ve aynı ürün serisinden alın.** Yörüngeler, saatler, bias'lar, duruş ve anten dosyası bir bütündür ([Kouba, 2015][kouba-2015]; [Loyer vd., 2021][loyer-2021]). Bir uydunun saati, onu hesaplayanların anten hakkında varsaydığı her şeyi içerir. Onlarınkinden farklı bir anten ofseti kullanmak bu uydunun ölçülerini kaydırır.
* **Enterpolasyon komşu değerler ister.** 11 yörünge konumundan geçen bir polinom ortada doğru, uçlarda kötüdür. Bir günün ilk ve son saati için önceki ve sonraki günün yörüngeleri gerekir.
* **Günler birbirine tam uymaz.** Bir analiz merkezinin her günlük çözümü ayrı hesaplanır. Gece yarısında yörüngeler santimetreler kadar ([Griffiths ve Ray, 2009][griffiths-ray-2009]), tek tek uyduların saatleri de benzer miktarlarda atlayabilir. Gece yarısını aşarak çalışan bir filtre için böyle bir atlama, her ambiguity'de küçük bir cycle slip gibi görünür. En basit çözüm her günü kendi başına işlemektir.

## 15.15 Sık yapılan hatalar

* **Formal hatalara güvenmek.** Bir gün sonra filtre bir milimetreden küçük bir hata bildirir. Gerçek hata bunun birkaç katıdır ([4. bölüm](04-least-squares.md), 4.8 kısmı; orada ölçümlere uyan bir formül de var).
* **Anteni unutmak.** Anten tipi bilinmiyorsa yükseklik 10 cm kayabilir. Alıcının kendisi hangi antenin bağlı olduğunu bilmez; bunu başlığa biri yazmıştır.
* **Yakınsamaya saçılıma bakarak karar vermek.** Float çözüm çok düzgün görünüp yine de gerçek değerden 5 cm uzakta olabilir. Ambiguity'ler yavaş değişir, hata da öyle.
* **Ürün serilerini karıştırmak**, yukarıya bakın.
* **Yükseklik açısı sınırını fazla yüksek seçmek.** Bu en kötü ölçüleri atar, onlarla birlikte yüksekliğin troposferden ayrılmasını da.
* **Her şeyi kestirmek.** Eklenen her bilinmeyen bilgiye mal olur. Örneğin kinematik modda troposfer gradyanları yatay konumdan neredeyse hiç ayrılamaz ve yazılım onları kestirmez.

## Özet

* PPP, referans istasyonunun yerine hassas yörünge ve saatleri ve eksiksiz modelleri koyar. Ölçüler ionosphere-free kod ve fazdır (15.2).
* Bilinmeyenler: konum, saat (her epokta yeni), sistemler arası bias'lar, zenit ıslak gecikmesi ve gradyanlar (random walk), uydunun her arkı için reel değerli bir ambiguity.
* İlk epokta faz yalnız ambiguity'leri belirler, konum koddan gelir.
* Faz, konum hatasını ancak uydulara giden doğrultuların değişmesiyle açığa çıkarır (15.7). Formal olarak $\sigma\propto t^{-3/2}$ olur; uygulamada süre iki katına çıkınca hatalar yarıya iner.
* Float çözümlerde en kötü yatay bileşen doğudur, çünkü uydular çoğunlukla kuzey-güney yönünde hareket eder.
* Yüksekliği, saati ve ıslak gecikmeyi yalnız alçak uydular ayırır. Modellenmeyen 1 mm zenit gecikmesi yaklaşık 3 mm yükseklik eder.
* Smoother, son epokun bilgisini ilk epoka kazandırır.
* Statik: bir saat sonra birkaç santimetre, bir gün sonra birkaç milimetre. Koordinatlar gelgitsizdir (tide-free), yörüngelerin çerçevesinde ve ölçülerin epokundadır.

## Alıştırmalar

**15.1** Galileo E1 (1575.42 MHz) ve E5a (1176.45 MHz) için $\alpha$, $\beta$, gürültü çarpanı ve $\lambda_{NL}$ değerlerini hesaplayın. Bu çift neden L1 ve L2'den daha iyidir?

**15.2** İlk epokta 9 GPS ve 7 Galileo uydusu ölçülüyor. Gradyan kestirmeyen statik bir PPP'nin ölçülerini ve bilinmeyenlerini sayın. Kaç fazla ölçü vardır? Hiçbir uydu eklenmez ve kaybolmazsa ikinci epokta ne değişir?

**15.3** Bir cephe geçerken zenit ıslak gecikmesi bir saatte 3 cm değişiyor. Bunu filtrenin süreç gürültüsüyle karşılaştırın. Süreç gürültüsü on kat küçük seçilirse ne olur?

**15.4** Saate $k$ sabitini ekleyip bütün ambiguity'lerden çıkarmanın ne kod residual'larını ($k$, kod gürültüsünün yanında küçükse) ne de faz residual'larını değiştirdiğini gösterin. $k$'yı hangi ölçüler belirler? Kod gürültüsü bağımsız ve 1.5 m ise 8 uyduyla 100 epok sonra hangi doğrulukla?

**15.5** Dosya başlığındaki anten yüksekliği 5 cm eksik yazılmış. Kestirilen konum nasıl değişir? Residual'larda bir şey görünür mü?

**15.6** $\sigma\propto t^{-3/2}$ yasasını (15.7) denkleminden, tek uydu ve tek bilinmeyen bileşen için, ambiguity de kestirilirken türetin: ölçüler $t_i=0,\Delta t,2\Delta t,\dots$ anlarında $v_i=-\dot u t_i \delta-A$ olsun. $2\times2$ boyutlu normal matrisi yazın, $A$ bilinmeyenini yok edin ve büyük $n$ için $\sigma_\delta^2=12 \sigma_L^2/(\dot u^2t^2n)$ olduğunu gösterin.

**15.7** (Bilgisayar) `converge` fonksiyonunu, kendi sistemler arası bias'ı olan ikinci bir uydu sistemini, `satellites(t, 3, 8, 29.6e6, np.radians(56))`, içerecek biçimde değiştirin. 30 dakika sonraki standart sapmalar kaç kat iyileşir? 15.11 kısmındaki tablonun ölçülen değerleriyle karşılaştırın.

**15.8** (Bilgisayar) 15.9 kısmındaki statik hesaptan wind-up düzeltmesini çıkarın, ama bu kez kinematik işleyin. Etki statik moddakinden büyük mü, küçük mü? Bütün uydularda aynı olan bir wind-up hatası nereye gider?

## Nerede kullanılıyor

* `pygnsslab.positioning.ppp`: `ppp` fonksiyonu, `PPPConfig` seçenekleri (15.4 kısmındaki bütün değerler onun alanlarıdır), smoother için `_rts_smooth`.
* `pygnsslab.pipeline`: `ppp_auto` her şeyi indirip hesabı çalıştırır, `ppp_files` sizin dosyalarınızla çalışır, `load_products` ürünleri okur ve duruşu denetler, `resolve_products` ürün serisini seçer.
* `pygnsslab.orbits.precise.PreciseEphemeris` (4. adımdan 7. adıma kadar), `models.tides` (8), `models.satellite` (10, 12, 13, 17), `models.troposphere` ve `models.vmf3` (18), `models.beidou` (15).

Yazılımın basitleştirmeleri: tek alıcı, tek filtre, ileriye ve istenirse geriye doğru. Residual testleri tek tek ölçülerin redundancy'sini (fazla ölçü payını) hesaba katmaz. GLONASS kod bias'ları kestirilmez. Islak gecikmenin mapping fonksiyonu, zenit gecikmesinden geriye kalan her şeye uygulanır.
Okyanus yüklemesi ve ikinci mertebeden iyonosfer etkisi istenirse uygulanır.

## Okuma önerileri

* [Zumberge vd. (1997)][zumberge-1997]: precise point positioning'i tanıtan makale.
* [Kouba ve Héroux (2001)][kouba-heroux-2001]: IGS yörüngeleri ve saatleriyle PPP, düzeltmelerin listesiyle birlikte.
* [Kouba (2015)][kouba-2015]: IGS ürünleri ve düzeltmeler için uygulamalı bir kılavuz.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: el kitabı, içinde PPP üzerine bir bölüm var.
* [Petit ve Luzum (2010)][petit-luzum-2010]: gelgitler, çerçeveler ve görelilik için konvansiyonlar.
* [Wanninger ve Beer (2015)][wanninger-beer-2015]: BeiDou-2'nin kod değişimleri.
* [Johnston vd. (2017)][johnston-2017]: Uluslararası GNSS Servisi (International GNSS Service) ve ürünleri.

[altamimi-2023a]: appendix-e-bibliography.md#altamimi-2023a
[altamimi-2023b]: appendix-e-bibliography.md#altamimi-2023b
[dach-2026]: appendix-e-bibliography.md#dach-2026
[ge-2008]: appendix-e-bibliography.md#ge-2008
[griffiths-ray-2009]: appendix-e-bibliography.md#griffiths-ray-2009
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kouba-heroux-2001]: appendix-e-bibliography.md#kouba-heroux-2001
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[rauch-1965]: appendix-e-bibliography.md#rauch-1965
[shi-2013]: appendix-e-bibliography.md#shi-2013
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wanninger-beer-2015]: appendix-e-bibliography.md#wanninger-beer-2015
[zumberge-1997]: appendix-e-bibliography.md#zumberge-1997
