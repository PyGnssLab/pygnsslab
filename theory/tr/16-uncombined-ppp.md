# 16. Uncombined işleme ve tek frekans

[15. bölümün](15-precise-point-positioning.md) ionosphere-free kombinasyonu, filtre daha veriyi görmeden iyonosferi atar. Bu akıllıca mı? Bu bölüm her
frekansın ölçülerini birleştirmeden, oldukları gibi işler (uncombined işleme) ve her uydunun iyonosfer gecikmesini kestirir. İki yolun ne zaman aynı
sonucu verdiğini, ne zaman vermediğini, üçüncü bir frekansın ve bir iyonosfer haritasının ne katabileceğini, yalnızca bir frekansı olan bir alıcıyla
hassas konum belirlemenin nasıl yapıldığını göreceğiz. Bölüm; [8. bölüme](08-observation-equations.md) (gözlem denklemleri),
[10. bölüme](10-ionosphere.md) (iyonosfer) ve [15. bölüme](15-precise-point-positioning.md) (PPP) dayanır.

## 16.1 Bir kombinasyonun bedeli

Ionosphere-free kombinasyon basit ve sağlamdır. Dört sakıncası vardır.

1. **Gürültü.** Kodun ve fazın gürültüsü, asıl ölçülerdekinin 2.98 katıdır (GPS L1 ve L2).
2. **İyonosfer hakkındaki bilgi kullanılamaz.** Bir harita, bir ağdan gelen düzeltme, hatta yalnızca gecikmenin düzgün değiştiği bilgisi: içinde
   iyonosfer bulunmayan bir denklemde bunların hiçbirine yer yoktur.
3. **İkiden çok frekans** doğal biçimde yerleşmez. Üç frekansla birden fazla ionosphere-free kombinasyon vardır ve bunların hataları korelasyonludur.
4. **Tek frekans** bir kombinasyona yetmez.

Öteki yol jeodezide eskiden beri bilinir: bilinmeyeni yok etme, kestir. O zaman her ölçü dengelemeye kendi basit gürültüsüyle girer
([Schönemann vd., 2011][schonemann-2011]).

## 16.2 Denklemler

$s$ uydusu ve $j$ frekansı için, $\mu_j=(f_1/f_j)^2$ ve birinci frekanstaki kodun gecikmesi $I^s$ olmak üzere denklemler şöyledir:

```math
\begin{aligned}
P_j^s&=g^s+c\,dt_r+b_{r,j}+\mu_jI^s+\varepsilon_{P},\\
L_j^s&=g^s+c\,dt_r-\mu_jI^s+\lambda_j\,\omega^s+A_j^s+\varepsilon_{L}.
\end{aligned} \tag{16.1}
```

Burada $g^s$, bütün frekanslarda aynı olan ve modeli elimizde bulunan her şeyin yerini tutar: uzaklık, uydu saati, troposfer, görelilik. Uyduların
bias'ları ürünün değerleriyle zaten düzeltilmiştir. Artık her uydu bir bilinmeyen daha, $I^s$, ve her frekans için bir ambiguity getirir. Buna
karşılık toplam iki ölçü yerine frekans başına iki ölçü vardır.

```python
import numpy as np

C = 299792458.0
signals = {"GPS L1 L2": (1575.42, 1227.60), "GPS L1 L2 L5": (1575.42, 1227.60, 1176.45),
           "Galileo E1 E5a": (1575.42, 1176.45), "Galileo E1 E5a E5b": (1575.42, 1176.45, 1207.14)}
print("signals                mu                       noise of the range")
for name, f in signals.items():
    mu = (f[0] / np.array(f))**2
    A = np.column_stack([np.ones(len(f)), mu])                        # unknown: range and ionosphere, observed: one code per frequency
    print(f"{name:22s} {str(np.round(mu, 4)):26s} {np.sqrt(np.linalg.inv(A.T @ A)[0, 0]):.2f} sigma")
f1, f2, f5 = (1e6 * v for v in signals["GPS L1 L2 L5"])
print(f"1 TECU on L1: {40.308193e16 / f1**2:.3f} m;  wavelengths L1-L2: {C / (f1 - f2):.3f} m, L2-L5: {C / (f2 - f5):.2f} m, E5b-E5a: {C / 30.69e6:.2f} m")
```

```text
signals                mu                       noise of the range
GPS L1 L2              [1.     1.6469]            2.98 sigma
GPS L1 L2 L5           [1.     1.6469 1.7933]     2.55 sigma
Galileo E1 E5a         [1.     1.7933]            2.59 sigma
Galileo E1 E5a E5b     [1.     1.7933 1.7032]     2.51 sigma
1 TECU on L1: 0.162 m;  wavelengths L1-L2: 0.862 m, L2-L5: 5.86 m, E5b-E5a: 9.77 m
```

Son sütun, iyonosfer bilinmediğinde ve bütün kodların gürültüsü aynı olduğunda uzaklığın gürültüsüdür. İki frekans için en küçük kareler, tam olarak
ionosphere-free kombinasyonun çarpanını bulur. Bu rastlantı değildir. İki ölçünün ve iki bilinmeyenin tek bir çözümü vardır, o da bu kombinasyondur.
Üçüncü frekans çarpanı pek az iyileştirir, çünkü ikincisine yakındır.

## 16.3 Ne kestirilebilir, ne kestirilemez

### Bir rank eksikliği

(16.1) denklemini olduğu gibi alıp bütün bilinmeyenlerini kurarsak normal denklem matrisinin tersi alınamaz. İki frekansın kodlarını, $m$ uyduyu ve
bir epoku ele alalım; bilinmeyenler $c dt_r$, $b_{r,1}$, $b_{r,2}$ ve $I^1,\dots,I^m$ olsun. Bilinmeyenlerdeki hangi değişiklikler bütün ölçüleri
olduğu gibi bırakır? Böyle iki değişiklik vardır:

* $c dt_r+k$, $b_{r,1}-k$, $b_{r,2}-k$. İleride olan bir saat, iki frekansta da daha uzun kablolardan ayırt edilemez.
* Bütün uydular için $I^s+k$, ayrıca $b_{r,1}-k$, $b_{r,2}-\mu_2k$. Her yerde daha çok iyonosfer, aynı orandaki bias'lardan ayırt edilemez.

Böyle her yön, tasarım matrisinin *sıfır uzayında* (null space) bir vektördür. Bunların sayısına *rank eksikliği* (rank defect) denir; burada 2'dir.

```python
m, mu2 = 6, (f1 / f2)**2
A = np.zeros((2 * m, 3 + m))                                          # unknowns: clock, b1, b2, I of six satellites
A[:, 0] = 1
A[:m, 1], A[m:, 2] = 1, 1
A[:m, 3:], A[m:, 3:] = np.eye(m), mu2 * np.eye(m)
print("unknowns", A.shape[1], " rank", np.linalg.matrix_rank(A))
for name, v in (("clock and biases", [1, -1, -1] + [0] * m), ("ionosphere and biases", [0, -1, -mu2] + [1] * m)):
    print(f"{name:22s} changes the observations by at most {np.abs(A @ np.array(v)).max():.1f}")
```

```text
unknowns 9  rank 7
clock and biases       changes the observations by at most 0.0
ionosphere and biases  changes the observations by at most 0.0
```

### Datum seçmek

Aynı şey nivelmanda da olur. Yükseklik farkları ilk noktanın yüksekliğini söylemez. Bir noktayı sabitler, yüksekliğine sıfır deriz; bütün öteki
yükseklikler *ona göredir*. Rank eksikliği, eksikliğin sayısı kadar bilinmeyen sabitlenerek giderilir. Bu seçime *S-basis* (S bazı) denir
([Odijk vd., 2016][odijk-2016]). Seçim, geri kalan bilinmeyenlerin anlamını değiştirir, ama ölçülere uyumu ve konumu değiştirmez.

Burada alışılmış seçim $b_{r,1}=b_{r,2}=0$ olur. O zaman $c dt_r$ ve $I^s$ yerine neyi kestirmiş oluruz? Öyle $\tilde t$ ve $\tilde I^s$ arıyoruz ki
iki frekanstaki kodlar öncekiyle aynı kalsın:

```math
c\,dt_r+b_{r,1}+I^s=\tilde t+\tilde I^s,\qquad c\,dt_r+b_{r,2}+\mu_2I^s=\tilde t+\mu_2\tilde I^s . \tag{16.2}
```

İkinci denklemden birincisini çıkarır, $\tilde I^s$ için çözer ve sonucu yerine koyarız:

```math
\tilde I^s=I^s+d,\quad d=\frac{b_{r,2}-b_{r,1}}{\mu_2-1};\qquad
\tilde t=c\,dt_r+b_{r,1}-d=c\,dt_r+\underbrace{\frac{\mu_2\,b_{r,1}-b_{r,2}}{\mu_2-1}}_{b_{IF}} . \tag{16.3}
```

Bu iki sonucu sözle okuyalım:

* **Kestirilen saat, alıcı saati artı alıcı bias'larının ionosphere-free kombinasyonudur.** Çünkü $\alpha=\mu_2/(\mu_2-1)$ ve $\beta=-1/(\mu_2-1)$
  olduğundan $b_{IF}=\alpha b_{r,1}+\beta b_{r,2}$ olur. Bu, 15. bölümdeki saatin aynısıdır.
* **Kestirilen iyonosfer, iyonosfer artı alıcı bias'larının ölçeklenmiş farkıdır**; bu farka *diferansiyel kod bias'ı* (differential code bias, DCB)
  denir. Bir uydu sisteminin bütün uyduları için aynıdır.

Kodlar arasındaki 10 ns'lik alıcı bias'ı 3.0 m eder; bu da $d=3.0/0.647=4.6$ m iyonosfer, yani 29 TECU demektir. Demek ki kestirilen gecikmeler gerçek
gecikmelerden çok uzak, hatta negatif olabilir. Konum için bunun önemi yoktur. Elektron içeriğini isteyen ise $d$ değerini gidermek zorundadır
([23. bölüm](23-atmosphere-sounding.md)).

Fazlara ne olur? (16.1) içinde $c dt_r=\tilde t-b_{IF}$ ve $I^s=\tilde I^s-d$ koyarız:

```math
L_j^s=g^s+\tilde t-\mu_j\tilde I^s+\lambda_j\omega^s+\tilde A_j^s,\qquad \tilde A_j^s=A_j^s-b_{IF}+\mu_jd . \tag{16.4}
```

Eklenen terimler uyduya bağlı değildir. Bir frekansın bütün ambiguity'lerini aynı miktarda kaydırırlar. *İki uydu arasındaki farkta* yok olurlar;
üründen gelen uydu faz bias'ları da kullanılırsa bu fark, $\lambda_j$ ile bir tam sayının çarpımıdır. [19. bölümün](19-ppp-ar.md) tam sayı yöntemleri
bu yüzden, aynı sinyallerle izlenen uydular arasındaki farklarla çalışır.

[Odijk vd. (2016)][odijk-2016], uncombined modeller için böyle birleşmiş parametrelerin listelerini türetir. Yöntem hep aynıdır: sıfır uzayını bul,
o kadar bilinmeyeni sabitle, ötekilerin o zaman neyi içerdiğini hesapla.

## 16.4 Sonuç öncekiyle aynı mı?

### Bir ölçüye mal olan bilinmeyen

Bir uydunun bir epokunu ele alalım. $I$ bilinmeyeni bütün ölçülerde bilinen çarpanlarla bulunur; bu çarpanları $\mathbf m$ vektöründe toplayalım:
$\mathbf y=\mathbf A\mathbf x+\mathbf m I+\boldsymbol\varepsilon$. $I$ hakkında hiçbir şey bilinmiyor. İki yol vardır:

* $I$ bilinmeyenini $\mathbf x$ ile birlikte kestirmek;
* denklemleri, satırları $\mathbf B\mathbf m=\mathbf 0$ koşulunu sağlayan bütün bağımsız kombinasyonlar olan bir $\mathbf B$ matrisiyle çarpmak.
  Böylece iyonosfer yok olur: $\mathbf B\mathbf y=\mathbf B\mathbf A \mathbf x+\mathbf B\boldsymbol\varepsilon$; kovaryans da
  $\mathbf B\mathbf R\mathbf B^\top$ olur.

*İki yol da aynı $\hat{\mathbf x}$ kestirimini ve aynı kovaryansı verir.* Bunu görmek için $\mathbf B$ matrisini $\mathbf a^\top\mathbf m\neq0$ olan
bir $\mathbf a^\top$ satırıyla tamamlayalım; satırı, gürültüsü $\mathbf B\mathbf y$ vektörünün gürültüsüyle korelasyonsuz olacak biçimde seçelim.
Ölçülerin tersi alınabilen bir dönüşümü, kovaryans da birlikte dönüştürülürse, en küçük kareler çözümünü hiçbir zaman değiştirmez. Dönüştürülmüş
sistemde $I$ bilinmeyeni yalnızca eklenen tek denklemde bulunur. Orada geriye ne kalıyorsa onu üstlenir ve bu denklemin residual'ı her $\mathbf x$
için sıfır olur. Demek ki bu denklem $\mathbf x$ hakkında hiçbir şey söylemez ve $I$ ile birlikte silinebilir. Geriye $\mathbf B$ ile kurulan sistem
kalır. (Bu, [4. bölümün](04-least-squares.md) 4.11 kısmındaki yok etme işleminin başka sözlerle anlatılmış halidir.)

İki frekansta kod ve fazla dört ölçü vardır, yani $\mathbf B$ matrisinin *üç* satırı olur. Bunlardan ikisi ionosphere-free kod ve ionosphere-free
fazdır. Üçüncüsü örneğin şudur:

```math
(P_2-P_1)-(L_1-L_2)=-(A_1-A_2)+\text{bias'lar}+\text{gürültü} . \tag{16.5}
```

Bunun içinde ne geometri ne saat ne de iyonosfer vardır; yalnızca iki ambiguity'nin farkı ve gürültü bulunur. 15. bölümün hesap motoru bu denklemi
dışarıda bırakır. Bununla bir şey kaybeder mi? Denklem, başka hiç kimsenin ihtiyaç duymadığı bir bilinmeyeni, $A_1-A_2$ farkını belirler. Ama
gürültüsü ionosphere-free kodun gürültüsüyle korelasyonludur, çünkü ikisi de $P_1$ ve $P_2$ içerir. Bu korelasyon yoluyla biraz yardımı olabilir.

Ne kadar? Fazlar, uzaklıktaki ve iyonosferdeki *değişimleri* neredeyse hatasız söyler. O zaman kod yalnızca uydu başına iki sabit için gerekir:
$\alpha A_1+\beta A_2$ ve $A_1-A_2$. İki sabit için ortalaması alınmış iki kod: seçecek bir şey kalmaz ve birinci sabit tam olarak ionosphere-free
koddaki gibi belirlenir. Demek ki kusursuz faz sınırında sonuçlar özdeştir. Koddan 100 kat iyi bir fazla da uygulamada özdeş olmalıdırlar. Bunu bir
simülasyonla doğruluyoruz. Filtrenin bilinmeyenleri, (16.3) uygulandıktan sonra (16.1) denkleminin bilinmeyenleridir. Kombinasyonlu biçim *aynı*
programı kullanır; yalnızca ölçüleri, tasarım matrisini ve kovaryansı $\mathbf B$ matrisinin iki satırıyla çarpar.

```python
def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    """Earth-fixed positions (n, 3) [m] of satellites in circular orbits at time t [s]."""
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - 7.2921151467e-5 * t
    v = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(v) - np.sin(node) * np.sin(v) * np.cos(inc),
                                np.sin(node) * np.cos(v) + np.cos(node) * np.sin(v) * np.cos(inc), np.sin(v) * np.sin(inc)])

lat, lon = np.radians(47.0), np.radians(8.0)
enu = np.array([[-np.sin(lon), np.cos(lon), 0], [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]])

def directions(t):
    d = satellites(t) @ enu.T - np.array([0, 0, 6371e3])
    return d / np.linalg.norm(d, axis=1)[:, None]

METRES = 40.308193e16 / f1**2                                         # delay of one TECU on L1
def mapping(sin_e):
    """Slant over vertical electron content of a thin layer at 450 km."""
    return 1 / np.sqrt(1 - (6371 / 6821)**2 * (1 - sin_e**2))

def run(start, minutes, step=30.0, combined=False, q=0.02, vtec=20.0, noise=1.0, phase_sigma=0.003, map_sigma=None, seed=1):
    """Static PPP with simulated observations; error of the position and formal sigma [m] after every epoch.
    Unknowns: E N U, clock, wet delay, map bias, then per satellite I, A1, A2."""
    rng, n = np.random.default_rng(seed), 24
    x, Q = np.zeros(6 + 3 * n), np.diag([1e4] * 4 + [0.3**2, 30.0**2] + [30.0**2] * n + [60.0**2] * 2 * n)
    N = rng.integers(-50, 50, (n, 2)) * np.array([C / f1, C / f2])
    alpha, beta = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
    err, sig = [], []
    for k in range(int(minutes * 60 / step) + 1):
        u = directions(start + k * step)
        s = np.where(u[:, 2] > np.sin(np.radians(7.0)))[0]
        m, se = len(s), u[s, 2]
        ion, scale = METRES * vtec * mapping(se), np.sqrt(1 + 1 / se**2)
        sd = np.concatenate([0.3 * scale, 0.3 * scale, phase_sigma * scale, phase_sigma * scale])
        y = 30.0 + np.concatenate([ion, mu2 * ion, -ion + N[s, 0], -mu2 * ion + N[s, 1]]) + noise * sd * rng.standard_normal(4 * m)
        A = np.zeros((4 * m, x.size))
        A[:, :5] = np.tile(np.column_stack([-u[s], np.ones(m), 1 / se]), (4, 1))
        for row, factor in enumerate((1, mu2, -1, -mu2)):
            A[row * m + np.arange(m), 6 + s] = factor                 # ionosphere
        A[2 * m + np.arange(m), 6 + n + s] = 1                        # ambiguities
        A[3 * m + np.arange(m), 6 + 2 * n + s] = 1
        R = np.diag(sd**2)
        if combined:                                                  # ionosphere-free code and phase
            B = np.kron(np.array([[alpha, beta, 0, 0], [0, 0, alpha, beta]]), np.eye(m))
            y, A, R = B @ y, B @ A, B @ R @ B.T
        elif map_sigma is not None:                                   # pseudo-observations: I - bias = map
            H = np.zeros((m, x.size))
            H[np.arange(m), 6 + s], H[:, 5] = 1, -1
            y, A = np.concatenate([y, ion]), np.vstack([A, H])
            R = np.diag(np.concatenate([sd**2, (METRES * map_sigma * mapping(se))**2]))
        if k:
            Q[4, 4] += 1e-4**2 * step
            Q[6 + s, 6 + s] += q**2 * step
        Q[3, :] = Q[:, 3] = x[3] = 0.0
        Q[3, 3] = 1e4
        K = np.linalg.solve(A @ Q @ A.T + R, A @ Q).T
        x, Q = x + K @ (y - A @ x), Q - K @ A @ Q
        Q = 0.5 * (Q + Q.T)
        err.append(x[:3].copy())
        sig.append(np.sqrt(np.diag(Q)[:3]))
    return np.array(err), np.array(sig)

one, s1 = run(7200, 60, combined=True)
two, s2 = run(7200, 60, q=100.0)                                       # ionosphere free to change
print("minutes   error, ionosphere-free E N U [mm]    uncombined minus ionosphere-free [mm]    ratio of the formal sigmas")
for minutes in (0, 5, 15, 30, 60):
    k = 2 * minutes
    print(f"{minutes:5d}" + "{:12.1f}{:8.1f}{:8.1f}".format(*(1e3 * one[k])) + "{:20.1f}{:8.1f}{:8.1f}".format(*(1e3 * (two[k] - one[k])))
          + "{:16.3f}{:7.3f}{:7.3f}".format(*(s2[k] / s1[k])))
```

```text
minutes   error, ionosphere-free E N U [mm]    uncombined minus ionosphere-free [mm]    ratio of the formal sigmas
    0       -32.3  2995.4 -1014.3                25.8   -41.5    98.0           0.994  0.985  0.992
    5       210.2   -57.6   141.5                -5.8    -9.7   -37.5           0.998  0.997  0.997
   15        90.7    16.4   -51.0                 0.1    -1.8    -2.7           0.998  0.997  0.997
   30        -2.6    -7.2     3.5                -3.8    -2.0    -0.7           0.998  0.997  0.997
   60        -8.0     0.5   -16.8                -0.2     0.1    -1.3           0.997  0.997  0.997
```

İki çözüm birlikte yakınsar: aralarındaki fark belirsizliklerinin yanında küçüktür ve formal standart sapmalar birkaç dakika sonra binde birkaç
düzeyinde uyuşur. (İlk epokta farklıdırlar, çünkü iyonosfer için verilen 30 m'lik başlangıç belirsizliği sonsuz değildir.) Demek ki "uncombined ile
ionosphere-free eşdeğerdir" savı, iki frekanslı PPP için şu koşullarda doğrudur: **iyonosfere koşul konmamışsa, ambiguity'ler gerçel sayıysa ve faz
koddan çok daha hassassa**. Bu koşullardan herhangi birini kaldırın, uncombined çözümün kazanacağı bir şey olur. Son koşul için bir örnek: faz 10 cm
kadar kötü olsaydı uncombined filtre açıkça daha iyi olurdu.

```python
for sigma in (0.003, 0.1):
    a, b = run(7200, 60, combined=True, phase_sigma=sigma)[1][-1], run(7200, 60, q=100.0, phase_sigma=sigma)[1][-1]
    print(f"phase noise {1e3 * sigma:5.0f} mm: sigma E N U after one hour, ionosphere-free {np.round(1e3 * a)} mm, uncombined {np.round(1e3 * b)} mm")
```

```text
phase noise     3 mm: sigma E N U after one hour, ionosphere-free [23.  8. 19.] mm, uncombined [23.  8. 19.] mm
phase noise   100 mm: sigma E N U after one hour, ionosphere-free [118. 128. 360.] mm, uncombined [102.  71. 180.] mm
```

Aynısını gerçek veriyle yapıyoruz. Yazılımın iki hesap motoru, 15. bölümdeki üç saatlik ZIMM verisini iki frekansla, gradyansız ve serbestçe
değişebilen bir eğik gecikmeyle (slant delay) işliyor:

```python
from pygnsslab import io, pipeline
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

d = "tests/data/"
cod = d + "COD0OPSFIN_20241000000_"
prod = pipeline.load_products(cod + "ORB_sample.SP3.gz", cod + "CLK_sample.CLK.gz", d + "igs20_sample.atx.gz", cod + "OSB_GPS_sample.BIA.gz",
                              cod + "01D_01D_ERP.ERP.gz", cod + "ATT_sample.OBX.gz", d + "igs20_2309_satellites_sample.atx.gz")
obs = io.read_rinex_obs(d + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
given = (obs, prod.ephemeris, prod.antex, prod.bias, prod.erp)
free = ppp(*given, config=PPPConfig(estimate_gradients=False), attitude=prod.attitude)
raw = ppp_uc(*given, config=UCPPPConfig(systems="G", mode="static", frequencies=2, ambiguity_resolution=False, iono_noise=1.0), attitude=prod.attitude)
for minutes in (10, 30, 60, 120, 179):
    print(f"after {minutes:3d} minutes the engines differ by {1e3 * np.linalg.norm(raw.xyz[2 * minutes] - free.xyz[2 * minutes]):5.1f} mm")
```

```text
after  10 minutes the engines differ by   4.3 mm
after  30 minutes the engines differ by   1.1 mm
after  60 minutes the engines differ by   1.7 mm
after 120 minutes the engines differ by   0.4 mm
after 179 minutes the engines differ by   0.7 mm
```

## 16.5 Bir süreç olarak iyonosfer

Bir filtrede "hiçbir şey bilinmiyor" demekten fazlasını söyleyebiliriz. Bir uydunun gecikmesi düzgün değişir. Yazılım bir random walk kullanır:
gecikme bir epoktan ötekine, varyansı $q_I^2\Delta t$ olan rastgele bir miktar değişebilir. Bu bir bilgidir ve bilgi yardımcı olmalıdır. Ama doğru
bilgi midir?

Eğik gecikmenin nasıl değiştiğine bakın. En basit durumda istasyonun üzerindeki düşey elektron içeriği $V$ sabittir ve $I=V F(E)$ yalnızca uydu
hareket ettiği için değişir; burada $F$, (10.19) ile verilen mapping fonksiyonudur. 40 TECU'da, yani L1'de 6.5 m iken, beş dakikada 20°'den 22.5°'ye
yükselen bir uydunun gecikmesi 13.6 m'den 12.9 m'ye, 70 cm azalır. Sonraki beş dakikada yine buna yakın bir miktar ve yine *aynı yönde* azalır. Random
walk böyle davranmaz; o bir yukarı bir aşağı giderdi. (Sürekli bir değişimin ardından filtrenin ne kadar geride kaldığını
[5. bölüm](05-kalman-filter.md) hesaplar.)

$q_I=4$ mm/√s ile filtre, beş dakikada $0.004\sqrt{300}=7$ cm'lik bir değişimi olağan sayar. Gördüğü ise 70 cm'dir, on sigma, hem de her aralıkta.
Kalanı bir yere koymak zorundadır. Yükselen uyduların gecikmesi azalır, alçalanlarınki artar; bu her zaman yükseklik açısının bir fonksiyonudur. Bu
desen, yüksekliğin ve ıslak gecikmenin [15. bölümden](15-precise-point-positioning.md) bildiğimiz izlerine benzer. Filtre de bu yüzden yüksekliği
kaydırır.

Bunu ölçebiliriz. *Hiç gürültüsü olmayan* ölçüler simüle ediyoruz; böylece her hata, iyonosfer hakkındaki varsayımdan gelir:

```python
print("RMS error of the position after 4 hours, noise-free data, 40 TECU, E N U [mm]")
for step in (30.0, 300.0):
    for q in (0.001, 0.004, 0.02, 0.05):
        e = np.array([run(start, 240, step=step, q=q, vtec=40.0, noise=0.0)[0][-1] for start in range(0, 86164, 21600)])
        print(f"interval {step:4.0f} s, random walk {1e3 * q:4.0f} mm/sqrt(s):" + "{:8.1f}{:7.1f}{:7.1f}".format(*(1e3 * np.sqrt(np.mean(e**2, axis=0)))))
```

```text
RMS error of the position after 4 hours, noise-free data, 40 TECU, E N U [mm]
interval   30 s, random walk    1 mm/sqrt(s):    19.2    2.4  130.8
interval   30 s, random walk    4 mm/sqrt(s):     1.5    0.2    9.7
interval   30 s, random walk   20 mm/sqrt(s):     0.1    0.0    0.4
interval   30 s, random walk   50 mm/sqrt(s):     0.0    0.0    0.0
interval  300 s, random walk    1 mm/sqrt(s):    73.7   13.0  678.6
interval  300 s, random walk    4 mm/sqrt(s):     9.2    1.5   71.1
interval  300 s, random walk   20 mm/sqrt(s):     0.4    0.1    3.0
interval  300 s, random walk   50 mm/sqrt(s):     0.1    0.0    0.5
```

![Eğik iyonosfer gecikmesi için fazla katı bir random walk'un yol açtığı yükseklik hatası, 30 ve 300 saniyelik örnekleme aralıkları için](figures/ch16-iono-noise.svg)

*Ölçü gürültüsü olmayan simülasyon: hatanın tamamı, iyonosfer hakkındaki yanlış varsayımdan doğar. Hata, elektron içeriğiyle ve örnekleme aralığıyla
büyür.*

Fazla katı bir model, hiç model olmamasından daha kötüdür ve formal hatalar bunu ele vermez: büyüyecekleri yerde biraz küçülürler. Uzun aralık daha
kötüdür, çünkü değişim $\Delta t$ gibi, izin verilen değişim ise $\sqrt{\Delta t}$ gibi büyür.

Yazılım bunu acı deneyimle öğrendi. pygnsslab ile ölçülmüştür: güneş etkinliğinin yüksek olduğu bir günde sekiz istasyonun 24 saatlik statik
çözümlerinde yükseklik hatası, eski varsayılan değer olan 4 mm/√s ile 11.9 mm RMS, bugünkü değer olan 20 mm/√s ile 6.6 mm oldu. Beş dakikada bir
epokla, eski değerde yükseklik 4 cm yanlış çıkıyordu.

Bu ders her süreç gürültüsü için geçerlidir. Fazla büyükse biraz hassasiyet kaybederiz. Fazla küçükse formal doğruluğu iyi görünen yanlış bir sonuç
alırız.

## 16.6 Üçüncü frekans

Modern uydular üç ve daha çok frekansta yayın yapar. Uncombined modelde yeni bir frekans, (16.1) denkleminde kendi $\mu_3$ değeri ve kendi
ambiguity'siyle birer kod ve faz satırı daha demektir. Yeni bir kombinasyon bulmak gerekmez.

**Bir bias daha.** Saat ve iyonosfer, ilk iki frekansın alıcı bias'larıyla tanımlanmıştı. Üçüncü frekansta $b_{r,3}$ bias'ını üstlenecek bir şey
kalmaz. (16.3) sonucunu üçüncü frekansın kod denklemine koyuyoruz:

```math
P_3^s=g^s+\tilde t+\mu_3\tilde I^s+\delta_3,\qquad \delta_3=b_{r,3}-b_{IF}-\mu_3d . \tag{16.6}
```

$\delta_3$ sabiti bir uydu sisteminin bütün uyduları için aynıdır ve ek bir bilinmeyen olması gerekir. Bunu unutan, saate ve iyonosfere metrelerce
hata yükler. Fazda ise bu sabit ambiguity'nin içinde kaybolur.

**Üçüncü frekans ne kazandırır?** Float çözüme az şey: 16.2 kısmı, gürültü için 2.98 yerine 2.55 göstermişti. Asıl çekici yanı tam sayılardadır.
L2 ile L5 birbirine yakındır ve fazlarının farkının dalga boyu $c/(f_2-f_5)=5.86$ m olur; buna *extra-wide-lane* denir. Kodun doğruluğu birkaç
desimetredir, bu da söz konusu dalga boyunun küçük bir kesridir; bu yüzden $N_2-N_5$ tam sayısı bir iki epok sonra bilinir. Bu tam sayıyla bir sonraki
kombinasyon, 0.86 m'lik wide-lane, kolaylaşır; tek tek ambiguity'lere kadar böyle inilir ([Geng ve Bock, 2013][geng-bock-2013]).
[19. bölüm](19-ppp-ar.md) bu merdiveni izler.

**Üçüncü frekans değişkense.** Ürünlerin saatleri, ilk iki frekansın ionosphere-free kombinasyonuna aittir. Bu, frekanslar arasında *uydunun içinde*
doğan gecikme farklarının sabit olduğunu varsayar. GPS'in Block IIF uydularının L5 sinyalinde bu farklar sabit değildir. L1 ve L5'ten bulunan görünür
saat, L1 ve L2'den bulunandan tepeden tepeye 10 ile 40 cm arasında farklıdır; bu fark, Güneş'in uyduyu aydınlatmasına bağlı olarak saatler içinde
değişir ([Montenbruck vd., 2012][montenbruck-2012]). Buna *inter-frequency clock bias* (IFCB, frekanslar arası saat bias'ı) denir. Böyle bir hatası
olan L5 fazı artık bir sabit artı bir tam sayı değildir. pygnsslab ile bir günde üç istasyonda yapılan ölçümde, iki görünür saatin farkı birkaç saat
içinde 3 ile 16 cm arasında değişti; bu, L5 fazında 2 ile 12 cm arası eder. Öteki GPS uydularında ise değişim en çok 1 cm dolayındaydı. Bununla baş
etmenin üç yolu vardır:

* Bias ürünü bu değişimi içerir. Wuhan Üniversitesi'nin ürünü ([Geng vd., 2022a][geng-2022a]) her 15 dakikada bir faz bias'ı verir. Yazılım bunu
  epok epok uygular ve geriye en çok 2 cm kalır.
* Üründe günde yalnızca bir değer varsa bu uyduların L5 fazı dışarıda bırakılır,
* ya da L5 ambiguity'lerinin bir random walk olarak yavaşça değişmesine izin verilir ve onları tam sayıya sabitlemeye çalışılmaz.

**Uygulamada işe yarıyor mu?** pygnsslab ile yapılan denemelerde, ilk fixed çözüme kadar geçen süre açısından yaramadı: bir istasyonda ikişer saatlik
36 soğuk başlangıçta uncombined hesap motoru iki frekansla medyan 12.8 dakikaya, üç frekansla 15.3 dakikaya ihtiyaç duydu. Daha çok sinyal hem daha
çok bilgi hem de doğru modellenmesi gereken daha çok şey getirir.

## 16.7 İyonosfer hakkında dışarıdan gelen bilgi

Küresel bir iyonosfer haritası, düşey elektron içeriğini her yer ve her zaman için verir. Bununla eğik gecikmeyi öngörebiliriz:
$I_{\text{map}}=\frac{\kappa}{f_1^2}V_{\text{map}}F(E)$. Filtrede bu öngörü bir *sanal ölçüdür* (pseudo-observation;
[Schaffrin ve Bock, 1988][schaffrin-bock-1988]): onu alıcı ölçmemiştir, ama her ölçü gibi bir değeri ve bir standart sapması vardır.

Datum konusunda dikkatli olmak gerekir. Harita, gerçek iyonosferi, $I^s$ değerini anlatır. Filtre ise (16.3) denklemindeki $\tilde I^s=I^s+d$ değerini
kestirir. Bu yüzden denklem şöyledir:

```math
I_{\text{map}}^s=\tilde I^s-d+\varepsilon_{\text{map}},\qquad \sigma_{\text{map}}=\frac{\kappa}{f_1^2}\,\sigma_V\,F(E), \tag{16.7}
```

burada $d$, her uydu sistemi için bir tane olmak üzere, ayrı bir bilinmeyendir. $d$ bilinmeyenini dışarıda bırakmak ciddi bir hata olurdu. O zaman
harita bütün gecikmeleri metrelerce çekerdi.

İşe yaraması için haritanın ne kadar iyi olması gerekir? Bir kod ölçüsünün gürültüsü 0.3 m, ionosphere-free kodunki yaklaşık 1 m'dir. İyonosfer
hakkındaki bir bilgi, ancak filtrenin birkaç epokta kendi başına bulduğundan daha iyiyse yardımcı olur. Küresel haritaların doğruluğu birkaç TECU'dur
([10. bölüm](10-ionosphere.md)); 2 ile 5 TECU arası, düşey doğrultuda 0.3 ile 0.8 m arası, eğik bir yolda daha fazla eder. Simülasyon, bunun ne
kazandırdığını ve daha iyi bir bilginin ne kazandıracağını gösteriyor. Koşul her epokta, hataları bağımsızmış gibi uygulanıyor; bu yüzden değerler
iyimserdir:

```python
print("sigma of the ionosphere information (vertical)    horizontal sigma [cm] after 2, 5, 10, 30 minutes")
for tecu in (None, 3.0, 0.5, 0.1):
    s = np.sqrt(np.mean([run(start, 30, map_sigma=tecu)[1]**2 for start in range(0, 86164, 14400)], axis=0))
    h = 100 * np.hypot(s[:, 0], s[:, 1])
    name = "none" if tecu is None else f"{tecu:.1f} TECU = {100 * METRES * tecu:4.1f} cm"
    print(f"{name:48s}" + "".join(f"{h[2 * k]:8.1f}" for k in (2, 5, 10, 30)))
```

```text
sigma of the ionosphere information (vertical)    horizontal sigma [cm] after 2, 5, 10, 30 minutes
none                                                77.2    38.9    19.8     5.0
3.0 TECU = 48.7 cm                                  46.5    26.2    14.9     4.6
0.5 TECU =  8.1 cm                                  24.4    15.1     9.4     3.6
0.1 TECU =  1.6 cm                                  22.8    14.1     8.7     3.3
```

![İlk 30 dakikada yatay standart sapma, iyonosfer hakkında bilgi olmadan ve farklı kalitede bilgiyle](figures/ch16-information.svg)

*Her epokta iyonosfer bilgisi kullanılan yakınsamanın simülasyonu. 8 cm ve daha iyi bilgi, ionosphere-free kodun gürültüdeki dezavantajını baştan
ortadan kaldırır.*

Bu iyimser varsayımla bile 3 TECU'luk bir harita, on dakika sonraki konumu yalnızca dörtte bir iyileştirir. Bir *referans istasyonları ağının*
sağladığı gibi birkaç santimetrelik bilgi ise hataları yarıya indirir ve en çok da tam sayıların aranmasına yardım eder. PPP-RTK'nın dayandığı düşünce
([Wübbena vd., 2005][wubbena-2005]) ve uncombined hesap motorlarının var olma nedenlerinden biri budur ([21. bölüm](21-network-rtk.md)). pygnsslab
ile yapılan ölçümde küresel harita, ilk fixed çözüme kadar geçen süreyi hiç kısaltmadı (haritayla 15.8 dakika, haritasız 15.3 dakika).

Yazılım, varsayılan olarak haritayı her epokta değil, yalnızca bir uydunun gecikmesi kurulurken kullanır. Bir haritanın hataları saatler boyunca aynı
kalır. Yüz kez yinelenen ve bağımsız sayılan bir hata, yüz kat fazla ağırlık alır.

## 16.8 Tek frekans

Basit alıcılar çoğu zaman yalnızca L1 ve E1 ölçer. O zaman iki frekansın kombinasyonu olmaz ve uydu başına iki ölçümüz vardır:

```math
P=g+c\,dt_r+I+\varepsilon_P,\qquad L=g+c\,dt_r-I+\lambda\,\omega+A+\varepsilon_L . \tag{16.8}
```

### Kod artı faz

İyonosferin iki denklemdeki işareti zıttır. Ortalamalarında iyonosfer bulunmaz:

```math
G=\frac{P+L}2=g+c\,dt_r+\frac{A+\lambda\,\omega}2+\frac{\varepsilon_P+\varepsilon_L}2 . \tag{16.9}
```

Bu kombinasyon GRAPHIC adıyla bilinir (*group and phase ionospheric calibration*; [Yunck, 1993][yunck-1993]). Tek frekansla ionosphere-free'dir. Fazın
gürültüsü önemsiz olduğundan gürültüsü kodunkinin yarısıdır: $\sigma_G=\sigma_P/2$. Bedeli, fazdaki gibi bir ambiguity'dir.

16.4 kısmındaki teoreme göre, iyonosfer hakkında hiçbir şey bilinmiyorsa iki ölçünün konum üzerine söyleyebileceği her şey budur. İki ölçü ve epok
başına bir $I$ bilinmeyeni vardır; o halde $\mathbf B$ matrisinin tek satırı olur ve bu satır (16.9) denklemidir. Buradaki eşdeğerlik tamdır, hiçbir
koşula bağlı değildir:

```python
rng, step, epochs = np.random.default_rng(4), 60.0, 120                # two hours in one adjustment
seen = [np.where(directions(k * step)[:, 2] > 0.17)[0] for k in range(epochs)]
total, count, basic = sum(len(s) for s in seen), 0, 3 + epochs + 24    # E N U, clock per epoch, A per satellite; then I per observation
A_both, y_both, A_mean, y_mean = [], [], [], []
for k, s in enumerate(seen):
    u = directions(k * step)
    for i in s:
        code, phase, w = np.zeros(basic + total), np.zeros(basic + total), u[i, 2]
        code[:3] = phase[:3] = -u[i]
        code[3 + k] = phase[3 + k] = phase[3 + epochs + i] = 1
        code[basic + count], phase[basic + count] = 1, -1
        p = 3.0 / w + 0.3 / w * rng.standard_normal()                 # the true position error is zero, the ionosphere 3 m / sin E
        l = -3.0 / w + 7.0 * i + 0.003 / w * rng.standard_normal()
        A_both += [code * w / 0.3, phase * w / 0.003]
        y_both += [p * w / 0.3, l * w / 0.003]
        A_mean.append((code + phase)[:basic] / 2 * w)
        y_mean.append((p + l) / 2 * w)
        count += 1
both = np.linalg.lstsq(np.array(A_both), np.array(y_both), rcond=None)[0][:3]
mean = np.linalg.lstsq(np.array(A_mean), np.array(y_mean), rcond=None)[0][:3]
print("ionosphere estimated: error E N U [m]", np.round(both, 3), "  same result with (P + L)/2:", np.abs(both - mean).max() < 1e-6)
```

```text
ionosphere estimated: error E N U [m] [ 0.112 -0.046  0.05 ]   same result with (P + L)/2: True
```

Çözümün iyileşmesi uzun zaman alır. Gürültüsü 15 cm çarpı yükseklik açısı çarpanıdır; iki frekanslı ionosphere-free fazda bu 9 mm'dir, yani 17 kat
fark vardır. 15. bölümdeki akıl yürütmeye göre yakınsama, bu gürültünün yönlerdeki değişime oranına bağlıdır. Ayrıca bir rank eksikliği vardır: saate
eklenip bütün $A/2$ değerlerinden çıkarılan bir sabit hiçbir şeyi değiştirmez. İlk epokta konum bulmak hiç mümkün değildir. (`lstsq`, bilinmeyenleri
en küçük olan çözümü verir; konum bu seçime bağlı değildir.)

### Harita kullanmak ve onu veriye düzelttirmek

İyonosfer hakkında büsbütün bilgisiz değiliz. Harita gecikmeyi birkaç desimetreye kadar verir ve hatası yavaş değişir. Yazılım gerçek gecikmeyi şöyle
modeller:

```math
I_k=M_k+t_k\,o_k+g_k . \tag{16.10}
```

Burada $M_k$, haritanın $k$ epokundaki eğik gecikmesidir. $o_k$, istasyonun üzerindeki düşey elektron içeriğinin bütün uydular için ortak olan
ofsetidir, birimi TECU'dur. $t_k=\frac{\kappa}{f_1^2}F(E_k)$, bir TECU'nun eğik gecikmesidir. $g_k$ ise bu uydunun geriye kalan farkıdır
([Shi vd., 2012][shi-2012] modeline benzer). Ofset bir random walk'tur. Kalan $g$ ise bir *Gauss-Markov sürecidir*
([5. bölüm](05-kalman-filter.md), 5.5 kısmı):

```math
g_k=\varphi\,g_{k-1}+w_k,\qquad \varphi=e^{-\Delta t/\tau},\qquad \mathrm{var}(w_k)=(1-\varphi^2)\,\sigma_g^2 . \tag{16.11}
```

Bu, tasmalı bir random walk'tur. Belleği $\tau$ korelasyon süresiyle söner (yazılımda bir saat), varyansı ise $\sigma_g^2$ düzeyinde kalır, çünkü
$\varphi^2\sigma_g^2+(1-\varphi^2)\sigma_g^2=\sigma_g^2$ eşitliği geçerlidir. Bir random walk haritayı bir süre sonra unuturdu. Bu süreç ise haritanın
$\sigma_g$ kadar iyi olduğunu hep hatırlar: 3 TECU (ya da harita kendisi için daha büyük bir değer bildiriyorsa o değer) çarpı mapping fonksiyonu.

Filtrenin durumu $I$ değerinin kendisidir. Geçişi nasıldır? (16.10) denkleminden $g_{k-1}=I_{k-1}-M_{k-1}-t_{k-1}o$ bulunur ve buradan şu çıkar:

```math
I_k=M_k+\varphi\,(I_{k-1}-M_{k-1})+(t_k-\varphi\,t_{k-1})\,o+w_k . \tag{16.12}
```

Sözle: gecikme haritadaki değişimleri izler, haritadan farkı söner, sönmeyen ofset ise taşınmaya devam eder. Son terim, $I$ durumunu $o$ durumuna
bağlar. Kovaryans matrisinde $I$ durumuna ait satırlar ve sütunlar, [5. bölümün](05-kalman-filter.md) $\boldsymbol\Phi\mathbf Q\boldsymbol\Phi^\top$
kuralının istediği gibi, buna göre birleştirilir.

Haritayı düzelten bilgi nereden gelir? $P-L=2I-A+\dots$ ifadesinden. Yükselen veya alçalan bir uydunun eğik gecikmesi çok değişir ve bu değişim, $V$
ile mapping fonksiyonundaki değişimin çarpımıdır. Verideki değişimi haritadaki değişimle karşılaştırmak, $V$ değerinin fazla büyük mü yoksa fazla
küçük mü olduğunu söyler.

Kısa süreli kararlılıktan ne kazanırız? 30 saniyede (16.11) süreci $\sigma_g\sqrt{2\Delta t/\tau}$ kadar değişir; bu, zenitte $0.49\sqrt{60/3600}=6$
cm eder. Demek ki *faz tek başına*, uzaklığın epoktan epoka değişimini birkaç santimetreye kadar verir; bu, (16.9) ile elde edilen 15 cm'den iyidir.
Bir saat içinde bellek silinir ve kod ile fazın kombinasyonu belirleyici olur.

### Islak gecikme

Tek frekansta üç şeyi birbirinden ayırmak zordur: iyonosferin mapping fonksiyonuyla çarpılan düşey elektron içeriği hatası, $1/\sin E$ ile çarpılan
ıslak gecikme ve yükseklik. (16.9) ölçüsünün gürültüsü bunları ayıramayacak kadar büyüktür. Bu yüzden zenit ıslak gecikmesi troposfer modeline yakın
tutulur: başlangıç standart sapması 30 cm yerine 2 cm'dir ve süreç gürültüsü yok denecek kadar azdır. Hava verisi kullanan bir troposfer modelinin
zenitteki doğruluğu 1 veya 2 cm, ampirik bir modelinki yaklaşık 4 cm'dir ([Böhm vd., 2015][bohm-2015]; [9. bölüm](09-troposphere.md)). Bir şey
biliyorsak bunu söylemeliyiz.

### Cycle slip'ler

Cycle slip'leri ortaya çıkaran kombinasyonlar iki frekans ister ([14. bölüm](14-data-quality.md)). Tek frekansta yazılım *bütün uyduları birbiriyle*
karşılaştırır. Fazın iki epok arasındaki değişimi eksi hesaplanan değişim, alıcının bilinmeyen hareketinin etkisi dışında, bütün uydularda aynı
olmalıdır. Buna uymayan uyduda slip vardır. Peki hangisidir? Test, çıkarıldığında ötekilerin birbiriyle uyuştuğu en küçük uydu grubunu arar. Küçük bir
grup yoksa bütün ambiguity'ler yeniden başlar. Bir çevrimlik slip 19 cm'dir, iyonosfer ve gürültü ise 30 saniyede birkaç santimetre değişir; bu yüzden
slip görülür.

Bir ayrıntı öğreticidir. Hesaplanan değişimde iki epok için de alıcının *aynı* konumu kullanılmalı, kestirilen başka hiçbir durum bulunmamalıdır. İlk
dakikalarda filtre, bir epoktan ötekine konumunu metrelerce, zenit gecikmesini santimetrelerce düzeltir. Her epokun hesaplanan fazı o epokun konumuyla
alınsaydı bu düzeltme bütün uydularda bir atlama gibi görünür, test de var olmayan slip'ler bulurdu. Genel olarak: iki epokun ölçülerini karşılaştıran
bir testin içinde, filtrenin bu arada öğrendikleri bulunmamalıdır.

### Ortalamayla azalmayan hatalar

Tam bir günün sonunda bu ne kadar doğru olabilir? Gürültü ortalamayla azalır. Ama kodda uydunun *yönüne* bağlı hatalar da vardır: çevreden gelen
yansımalar ve antenin özellikleri ([Wanninger vd., 2017][wanninger-2017]). Uydular izlerini yineler, bu hatalar da onlarla birlikte yinelenir.

Kodun hatası $e(\mathbf u)$ olsun. İki frekansta kod yalnızca başlangıçta ambiguity'leri bulmaya yardım eder. Sonra $10^4$ kat büyük bir ağırlıkla faz
belirleyici olur ve koddaki desimetrelik hatalar konumu bir milimetre kaydırır. Tek frekansta ise kod *her an* gereklidir, çünkü iyonosfer ancak kod
ile fazın farkıyla ayrılabilir. Hata (16.9) denklemine $\tfrac12$ çarpanıyla girer. $e=a u_E$ biçimindeki bir kod hatası, yani doğuda 10 cm fazla
uzun, batıda 10 cm fazla kısa ölçen bir kod, bir yer değiştirme gibi görünür:

```math
G\ \text{içinde:}\ \tfrac a2\,u_E=-\mathbf u\cdot\boldsymbol\delta\quad\text{burada}\quad \boldsymbol\delta=\bigl(-\tfrac a2,\,0,\,0\bigr) . \tag{16.13}
```

Konum $a/2$ kadar yanlıştır ve aynı türden daha çok veri yardımcı olmaz. Simülasyon (16.10) ile (16.12) arasındaki denklemlerin modelini, sabit bir
$o$ ofsetiyle ve bu kod hatası dışında kusursuz veriyle kullanıyor:

```python
def single(hours, code_error, step=120.0, sigma_v=3.0, tau=3600.0, two_frequencies=False):
    """Response of static PPP with one frequency (or two) to a direction-dependent error of the code [m]."""
    n = 24
    x, Q = np.zeros(6 + 3 * n), np.zeros((6 + 3 * n, 6 + 3 * n))      # E N U, clock, wet delay, offset of the map; I, A1, A2
    Q[:6, :6] = np.diag([1e4] * 4 + [0.02**2, 0.0 if two_frequencies else 3.0**2])
    known, last, phi = np.zeros(n, bool), np.zeros(n), np.exp(-step / tau)
    for k in range(int(hours * 3600 / step) + 1):
        u = directions(k * step)
        s = np.where(u[:, 2] > np.sin(np.radians(7.0)))[0]
        m, se = len(s), u[s, 2]
        for i in np.setdiff1d(np.arange(n), s):                       # a satellite that has set starts anew
            known[i] = False
            for j in (6 + i, 6 + n + i, 6 + 2 * n + i):
                Q[j, :] = Q[:, j] = x[j] = 0.0
        Q[3, :] = Q[:, 3] = x[3] = 0.0
        Q[3, 3] = 1e4
        for i, c in zip(s, METRES * mapping(se)):
            j = 6 + i
            if two_frequencies:
                Q[j, j] += 0.02**2 * step if known[i] else 900.0
            else:                                                     # (16.12) with M = 0
                f = phi if known[i] else 0.0
                couple = c - f * last[i]
                x[j] = f * x[j] + couple * x[5]
                Q[j, :] = f * Q[j, :] + couple * Q[5, :]
                Q[:, j] = f * Q[:, j] + couple * Q[:, 5]
                Q[j, j] += (1 - f**2) * (sigma_v * c)**2
            if not known[i]:
                Q[j + n, j + n] = Q[j + 2 * n, j + 2 * n] = 3600.0
            known[i], last[i] = True, c
        bands = 2 if two_frequencies else 1
        A, y, R = np.zeros((2 * bands * m, x.size)), np.zeros(2 * bands * m), np.zeros(2 * bands * m)
        A[:, :5] = np.tile(np.column_stack([-u[s], np.ones(m), 1 / se]), (2 * bands, 1))
        for b, factor in enumerate((1.0, mu2)[:bands]):
            code, phase = np.arange(m) + 2 * b * m, np.arange(m) + (2 * b + 1) * m
            A[code, 6 + s], A[phase, 6 + s], A[phase, 6 + (b + 1) * n + s] = factor, -factor, 1.0
            y[code] = code_error(u[s])
            R[code], R[phase] = 0.3**2 * (1 + 1 / se**2), 0.003**2 * (1 + 1 / se**2)
        K = np.linalg.solve(A @ Q @ A.T + np.diag(R), A @ Q).T
        x, Q = x + K @ (y - A @ x), Q - K @ A @ Q
        Q = 0.5 * (Q + Q.T)
    return 1e3 * x[:3], 1e3 * np.sqrt(np.diag(Q)[:3])

error = lambda u: 0.10 * u[:, 0]                                       # +10 cm in the east, -10 cm in the west
for name, both in (("one frequency", False), ("two frequencies", True)):
    for hours in (3, 24):
        e, s = single(hours, error, two_frequencies=both)
        print(f"{name:16s}{hours:3d} h: error in east {e[0]:6.1f} mm, formal sigma {s[0]:3.0f} mm")
```

```text
one frequency     3 h: error in east  -55.7 mm, formal sigma 109 mm
one frequency    24 h: error in east  -51.0 mm, formal sigma  22 mm
two frequencies   3 h: error in east   -0.6 mm, formal sigma   7 mm
two frequencies  24 h: error in east   -0.4 mm, formal sigma   2 mm
```

![Yöne bağlı 10 cm'lik bir kod hatasının bir gün boyunca yol açtığı konum hatası, tek frekansla ve iki frekansla](figures/ch16-code-error.svg)

*Gürültüsüz simülasyon: kod doğuda 10 cm fazla uzun, batıda 10 cm fazla kısadır. İki frekansta faz işi devralır ve hata kaybolur. Tek frekansta
hatanın yarısı konumda kalır.*

Tek frekanstaki hata, (16.13) denkleminin öngördüğü yarıdır; üç saat sonra da, tam bir gün sonra da böyledir. Formal standart sapma ise bunun altına
iner. Bu, gerçek veride de görülür: jeodezik istasyonlarda pygnsslab ile yapılan bir çalışmada 4 ila 5 cm'lik kaymalar, aralarında 18 ay bulunan
günlerde, tek başına GPS ile de tek başına Galileo ile de aynı kaldı ve kod bu hataları içermeyen bir kodla değiştirilince büyük ölçüde kayboldu.

### Doğruluk

pygnsslab ile ölçülmüştür, yalnızca L1 ve E1; bilinen koordinatlara göre RMS, milimetre cinsinden (doğu / kuzey / yukarı):

<!-- numbers from studies/single_frequency/README.md, quoted only in this table -->

| | jeodezik istasyonlar, GPS ve Galileo | patch antenli düşük maliyetli alıcılar, GPS |
|---|---:|---:|
| statik, 24 h | 24 / 25 / 61 | 74 / 76 / 138 |
| statik, 3 h | 41 / 31 / 66 | 168 / 111 / 222 |
| hareketli, ilk saatten sonraki her epok | 59 / 60 / 131 | 264 / 279 / 479 |
| aynı haritayla yalnızca kod | 468 / 613 / 1501 | 519 / 728 / 1557 |

Hareketli bir alıcıda faz, çözümü yalnızca koda göre jeodezik antenle yaklaşık on kat, ucuz antenle iki üç kat iyileştirir. Bir günün milimetreler
verdiği iki frekansla karşılaştırıldığında sonuç on kat daha kötüdür. Nedenini simülasyon açıklar: bir günlük çözümü sınırlayan gürültü değil, kodun
yöne bağlı hatalarıdır; basit bir antende bunlar daha büyüktür.

## 16.9 Hangi yöntem ne zaman?

| durum | yöntem |
|---|---|
| iki frekans, istenen konum | ionosphere-free. Basit, hızlı, iyonosfer hakkında varsayım yok |
| istenen elektron içeriği veya değişimleri | uncombined |
| bias takımı eksiksiz üç frekans | tam sayılar çözülecekse uncombined |
| bir ağdan gelen hassas iyonosfer düzeltmeleri | uncombined |
| tek frekans | haritayla uncombined |
| çok etkin iyonosfer | ionosphere-free veya büyük süreç gürültüsüyle uncombined |

Yazılımın hesap motorları arasında ölçülmüş karşılaştırma, kinematik modda ikişer saatlik 36 soğuk başlangıç:

| çözüm | ilk fixed çözüm, medyan | yakınsama, medyan / %90 | sonrasında yatay / yükseklik RMS |
|---|---:|---:|---:|
| ionosphere-free | 8.8 min | 8.8 / 14.0 min | 0.7 / 1.7 cm |
| uncombined, iki frekans | 12.8 min | 13.5 / 17.8 min | 1.0 / 2.6 cm |
| uncombined, üç frekans | 15.3 min | 15.3 / 21.3 min | 1.0 / 2.5 cm |
| uncombined, üç frekans ve harita | 15.8 min | 15.3 / 21.0 min | 1.0 / 2.5 cm |

("Yakınsama": hatalar yatayda 5 cm'nin, yükseklikte 10 cm'nin altında. Uncombined çözümler, iyonosfer için eski ve fazla katı olan 4 mm/√s'lik random
walk ile hesaplanmıştır; bugünkü değerle, birer saatlik 192 kinematik oturumla yapılan başka bir testte ilk fixed çözüm medyan olarak 13 dakika sonra
geldi, ionosphere-free hesap motorunda ise 10 dakika sonra.) İki frekansla yalnızca konum belirlemede burada eski yöntem kazanır. Kuramsal olarak
uncombined filtre daha kötü olamaz, çünkü aynı ölçüleri doğru kovaryansla kullanır. Uygulamada ise daha çok varsayıma dayanır ve iki hesap motoru tam
sayıları farklı yollarla arar. Kuram üst sınırı verir; bir programın bu sınıra ulaşmak için bunu hak etmesi gerekir.

## 16.10 Sık yapılan hatalar

* **Kestirilen eğik gecikmeleri iyonosfer sanmak.** İçlerinde alıcı bias'ı $d$ vardır ve negatif olabilirler.
* **Uydu bias'larını dışarıda bırakmak.** Referans sinyallerinin ionosphere-free kombinasyonunda bunlar saatle birlikte yok olur. Uncombined modelde
  *her* frekansın kod bias'ı gerekir, hem de daha float çözümde.
* **Bias parametresi olmadan iyonosfere koşul koymak.** O zaman alıcının bias'ı konuma geçer.
* **Çok az süreç gürültüsü.** Formal hatalar daha iyi görünür, sonuç ise daha kötüdür.
* **Farklı sinyallerle izlenen uyduları bir araya koymak**: aynı ambiguity grubuna veya tek bir bias'ın altına. $\delta_3$ ve $d$ yalnızca aynı
  kodlarla izlenen uydular için ortaktır.
* **Tek frekanslı çözümlerin formal doğruluğuna inanmak.** Kodun yöne bağlı hataları bunun içinde yoktur.

## Özet

* Uncombined model: kod $+\mu_jI$, faz $-\mu_jI$; uydu ve epok başına bir eğik gecikme, uydu ve frekans başına bir ambiguity (16.1).
* Alıcının kod bias'ları ayrılamaz: saat bunların ionosphere-free kombinasyonunu alır, iyonosfer $d=(b_{r,2}-b_{r,1})/(\mu_2-1)$ değerini alır,
  ambiguity'ler de bütün uydularda ortak olan miktarlarda kayar (16.3), (16.4).
* Koşul konmamış bir bilinmeyen kestirilebilir veya yok edilebilir; sonuç aynıdır. İki frekans, serbest iyonosfer ve gerçel sayı ambiguity'lerle
  uncombined çözüm ile ionosphere-free çözüm uyuşur.
* Üçüncü frekans, uydu sistemi başına bir alıcı bias'ı daha ister. Float çözümden çok tam sayılara yardım eder.
* Eğik gecikmelerin random walk'u, onların sürekli değişimine izin vermelidir. Yoksa yükseklik yanlış çıkar.
* Küresel harita, yakınsamayı hızlandıramayacak kadar kabadır. Birkaç santimetrelik bilgi ise hızlandırırdı.
* Tek frekans: $(P+L)/2$ ionosphere-free'dir ve gürültüsü kodunkinin yarısıdır. Gauss-Markov farkıyla kullanılan bir harita, iyonosferin kısa süreli
  kararlılığından yararlanır.
* Yöne bağlı kod hataları tek frekanslı konuma büyüklüklerinin yarısıyla girer ve ortalamayla azalmaz.

## Alıştırmalar

**16.1** L1, L2 ve L5 için $\mu$ değerini ve 1 TECU'nun metre cinsinden gecikmesini hesaplayın. Bu bölümün mapping fonksiyonuyla, 15° yükseklik
açısında 60 TECU'nun L5'teki gecikmesi ne kadardır?

**16.2** Zenite yakın bir uydunun kestirilen eğik gecikmesi $-2.3$ m. Harita 12 TECU diyor. $d$ değerini ve bundan, kodların alıcı bias'ları
arasındaki farkı metre ve nanosaniye cinsinden kestirin (L1 ve L2).

**16.3** Kodların (16.1) ionosphere-free kombinasyonunun, (16.3) denklemindeki $\tilde t$ saatini verdiğini gösterin.

**16.4** Üç frekans, bir uydu, yalnızca kodlar, eşit gürültü. İyonosfer bilinmiyorken uzaklığın en iyi kestiriminde üç kodun ağırlıklarını türetin.
Toplamlarının 1 ve $\sum w_j\mu_j=0$ olduğunu denetleyin.

**16.5** $(P+L)/2$ kombinasyonunun gürültüsünün $\sigma_P/2$ olduğunu gösterin. İyonosfer kusursuz bilinseydi hangi $aP+(1-a)L$ kombinasyonunun
gürültüsü en küçük olurdu?

**16.6** Düşey elektron içeriği sabahleyin saatte 4 TECU hızla düzenli olarak artıyor. Zenitteki bir uydunun L1'deki gecikmesi 30 s'de ve 300 s'de ne
kadar değişir? Bunu 20 mm/√s'lik random walk ile karşılaştırın.

**16.7** (16.12) denklemini (16.10) ve (16.11) denklemlerinden türetin. $\tau\to\infty$ ve $\tau\to0$ için neye dönüşür?

**16.8** (Bilgisayar) `run` fonksiyonunu, wide-lane'ler bilinecek biçimde değiştirin: bir uydunun iki ambiguity'sinin başlangıç kovaryansı dört
elemanın hepsinde $60^2$, köşegende ayrıca artı $10^{-6}$ olsun; başlangıç değerleri de gerçek değerler olsun. Uncombined çözüm (`q=100`) 10 dakika
sonra kaç kat iyileşir? Ionosphere-free ölçüler tek başlarına bu bilgiyi neden kullanamaz?

## Nerede kullanılıyor

* `pygnsslab.positioning.ppp_uc`: `ppp_uc` fonksiyonu, seçenekleri `UCPPPConfig`; `UCPPPConfig.single()` tek frekans için gereken değerleri ayarlar.
* `pygnsslab.preprocess.cycle_slip`: tek frekans için `detect_arcs_single` ve `time_difference_slips`.
* `pygnsslab.models.ionosphere`: `slm_mapping`, `pierce_point`; haritalar için `pygnsslab.io.ionex`.
* `pygnsslab.pipeline.ppp_uc_auto` ve `ppp_uc_files`.

Yazılımın basitleştirmeleri: yalnızca ileri yönde çalışan bir filtre vardır, smoother yoktur. Eğik gecikmelerin random walk'u, ölçekleme ayrıca
istenmedikçe, bütün yükseklik açılarında aynı büyüklüktedir. Gecikme, ince bir tabakanın gecikmesidir. GLONASS işlenmez. On dakika görünmeyen bir
uyduya yeni bir eğik gecikme verilir. Tek frekansta tam sayılar çözülmez.

## Okuma önerileri

* [Schönemann vd. (2011)][schonemann-2011]: çok sistemli GNSS analizinde asıl ölçülerin işlenmesi.
* [Odijk vd. (2016)][odijk-2016]: uncombined modellerde hangi parametrelerin kestirilebileceği; S-sistemleri kuramıyla çıkarılmıştır.
* [Geng ve Bock (2013)][geng-bock-2013]: üç frekansla PPP ve ambiguity çözümü.
* [Geng vd. (2022a)][geng-2022a], [Geng vd. (2022b)][geng-2022b]: Wuhan Üniversitesi'nden bütün frekanslar için faz bias'ları.
* [Montenbruck vd. (2012)][montenbruck-2012]: Block IIF uydularının L5 sinyalindeki değişimler.
* [Yunck (1993)][yunck-1993], [Yunck (1996)][yunck-1996]: tek frekansta kod ile fazın kombinasyonu.
* [Shi vd. (2012)][shi-2012]: tek frekanslı PPP'de iyonosferi koşullu bir süreç olarak ele almak.
* [Hernández-Pajares vd. (2009)][hernandez-pajares-2009]: IGS'nin küresel iyonosfer haritaları ve kaliteleri.

[bohm-2015]: appendix-e-bibliography.md#bohm-2015
[geng-2022a]: appendix-e-bibliography.md#geng-2022a
[geng-2022b]: appendix-e-bibliography.md#geng-2022b
[geng-bock-2013]: appendix-e-bibliography.md#geng-bock-2013
[hernandez-pajares-2009]: appendix-e-bibliography.md#hernandez-pajares-2009
[montenbruck-2012]: appendix-e-bibliography.md#montenbruck-2012
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[schaffrin-bock-1988]: appendix-e-bibliography.md#schaffrin-bock-1988
[schonemann-2011]: appendix-e-bibliography.md#schonemann-2011
[shi-2012]: appendix-e-bibliography.md#shi-2012
[wanninger-2017]: appendix-e-bibliography.md#wanninger-2017
[wubbena-2005]: appendix-e-bibliography.md#wubbena-2005
[yunck-1993]: appendix-e-bibliography.md#yunck-1993
[yunck-1996]: appendix-e-bibliography.md#yunck-1996
