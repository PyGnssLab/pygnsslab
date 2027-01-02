# 19. PPP'de tam sayı ambiguity'ler

PPP'de tek bir alıcı kendi başına çalışır. Farkı alınarak uyduların bias'larını yok edecek bir base istasyonu yoktur; bu yüzden filtrenin kestirdiği ambiguity'ler tam sayı değildir. Yine de içlerinde tam sayılar vardır; bunlar, birinin belirleyip yayımlaması gereken bias'ların altında gizlidir. Bu bölüm bunların hangi bias'lar olduğunu, bir istasyon ağının onları nasıl bulduğunu, kullanıcının onları nasıl giderip tam sayıları iki adımda çözdüğünü ve bunun neden bir saniye değil de on dakika sürdüğünü gösterir. Yönteme **ambiguity çözümlü PPP** (PPP with ambiguity resolution), kısaca PPP-AR denir. Bize PPP ([15. bölüm](15-precise-point-positioning.md)), ölçü kombinasyonları ([8. bölüm](08-observation-equations.md)) ve tam sayı kestirimi ([17. bölüm](17-integer-ambiguities.md)) gerekecek.

## 19.1 PPP'nin ambiguity'leri neden tam sayı değildir

[15. bölümdeki](15-precise-point-positioning.md) filtre ionosphere-free kombinasyonları kullanır. Bunları şu katsayılarla yazıyoruz:

```math
\alpha_1=\frac{f_1^2}{f_1^2-f_2^2},\qquad \alpha_2=-\frac{f_2^2}{f_1^2-f_2^2},\qquad \alpha_1+\alpha_2=1 \tag{19.1}
```

(15. bölümde bunlara $\alpha$ ve $\beta$ denmişti; burada $\beta$ faz bias'ları için gerekli.) İki frekansta değeri olan herhangi bir $x$ büyüklüğü için $x_{IF}=\alpha_1x_1+\alpha_2x_2$ olur. Bütün bias'larla birlikte tam denklemler şöyledir:

```math
\begin{aligned}
P_{IF}&=\rho+c\,dt_r-c\,dt^s+T+b_{r,IF}+b^s_{IF}+\varepsilon,\\
L_{IF}&=\rho+c\,dt_r-c\,dt^s+T+\alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2+\beta_{r,IF}+\beta^s_{IF}+\varepsilon .
\end{aligned} \tag{19.2}
```

(Wind-up'ın düzeltilmiş olduğunu varsayıyoruz.) Bir saat hatası ancak kod bias'larıyla birlikte belirlenebilir. Bu yüzden gerçekte elimizde olan saat hataları şunlardır:

```math
c\,d\tilde t_r=c\,dt_r+b_{r,IF},\qquad c\,d\tilde t^s=c\,dt^s-b^s_{IF}. \tag{19.3}
```

Birincisini filtremiz kestirir, ikincisini analiz merkezi yayımlar. Bunları faz denkleminde yerine koyup geri kalanları topluyoruz:

```math
L_{IF}=\rho+c\,d\tilde t_r-c\,d\tilde t^s+T+A,\qquad
A=\alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2+\underbrace{(\beta_{r,IF}-b_{r,IF})}_{d_r}+\underbrace{(\beta^s_{IF}-b^s_{IF})}_{d^s}. \tag{19.4}
```

Filtrenin metre cinsinden kestirdiği büyüklük bu $A$ değeridir. Onunla bir tam sayı arasında iki engel vardır. Birincisi, bu değer iki tam sayının elverişsiz katsayılarla karışımıdır. İkincisi, içinde biri alıcının, biri uydunun bias'ı olan $d_r$ ve $d^s$ vardır. Bunlar filtrelerden, kablolardan ve yükselteçlerden gelir ve herhangi bir büyüklükte olabilen gerçel sayılardır ([Ge vd., 2008][ge-2008]).

**Alıcı kısmı**, aynı sinyallerle izlendikleri sürece bütün uydular için aynıdır. İki uydu arasındaki fark ($\nabla$ ile gösterilir) onu yok eder. Tek bir uydunun tek bir tam sayısı hiçbir zaman bulunamaz, ama farklar bulunabilir. Bunun bedeli yalnızca her uydu grubunda bir ambiguity'dir.

**Uydu kısmı** ise kalır: $\nabla d^s$. Bir bazda bu terim, base istasyonuyla alınan farkta yok olurdu. PPP'de onu bilmemiz gerekir. Peki ne kadar iyi bilmeliyiz? Yaklaşık 11 cm'lik dalga boyunun dörtte biri kadar bir hata bile yuvarlamayı güvenilmez kılar. Bias'lar aşağı yukarı bir santimetreye kadar bilinmelidir.

## 19.2 İki tam sayı: wide-lane ve narrow-lane

Önce iki tam sayının karışımını ele alıyoruz. **Wide-lane ambiguity** $N_{WL}=N_1-N_2$ ile $N_2=N_1-N_{WL}$ yazıyoruz. $\alpha_1\lambda_1=cf_1/(f_1^2-f_2^2)$ ve $\alpha_2\lambda_2=-cf_2/(f_1^2-f_2^2)$ olduğundan şunu elde ederiz:

```math
\alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2=\frac{c\,(f_1-f_2)}{f_1^2-f_2^2}N_1+\frac{c\,f_2}{f_1^2-f_2^2}N_{WL}=\lambda_{NL}N_1+\beta_{WL}N_{WL}, \tag{19.5}
```

```math
\lambda_{NL}=\frac{c}{f_1+f_2},\qquad \beta_{WL}=\frac{c\,f_2}{f_1^2-f_2^2}. \tag{19.6}
```

Bu, [8. bölümdeki](08-observation-equations.md) (8.32) denklemidir. $\beta$ harfinin iki kullanımını karıştırmayın: $WL$ indisli $\beta_{WL}$, frekanslardan hesaplanan, metre cinsinden bilinen bir katsayıdır. Öbür bütün $\beta$ büyüklükleri ($\beta_{r,j}$, $\beta^s_j$, $\beta^s_{IF}$) faz bias'larıdır. Wide-lane $N_{WL}$ biliniyorsa ionosphere-free ambiguity'de bilinmeyen tek bir tam sayı kalır: $N_1$. Onun dalga boyu, yaklaşık 11 cm olan **narrow-lane dalga boyu** $\lambda_{NL}$ değeridir.

Üstelik wide-lane ayrıca bulunabilir. [8. bölümdeki](08-observation-equations.md) Melbourne-Wübbena kombinasyonu ([Melbourne, 1985][melbourne-1985]; [Wübbena, 1985][wubbena-1985]), wide-lane fazdan narrow-lane kodu çıkarır. Geometri, saatler, troposfer ve iyonosfer yok olur; dalga boyu 86 cm'dir:

```math
M=\frac1{\lambda_{WL}}\left[\frac{f_1L_1-f_2L_2}{f_1-f_2}-\frac{f_1P_1+f_2P_2}{f_1+f_2}\right]=N_{WL}+w_r+w^s+\varepsilon,\qquad \lambda_{WL}=\frac{c}{f_1-f_2}. \tag{19.7}
```

Alıcının ve uydunun bias'ları, bu kombinasyona ölçülerle aynı biçimde girer:

```math
w^s=\frac1{\lambda_{WL}}\left[\frac{f_1\beta^s_1-f_2\beta^s_2}{f_1-f_2}-\frac{f_1b^s_1+f_2b^s_2}{f_1+f_2}\right],\qquad w_r\ \text{aynı biçimde}. \tag{19.8}
```

Demek ki kullanıcının her uydu çifti için, ikisi de çevrim (cycle) cinsinden iki denklemi vardır:

```math
\begin{aligned}
\nabla M&=\nabla N_{WL}+\nabla w^s+\varepsilon,\\
\frac{\nabla A-\beta_{WL}\nabla N_{WL}}{\lambda_{NL}}&=\nabla N_1+\frac{\nabla d^s}{\lambda_{NL}}+\varepsilon .
\end{aligned} \tag{19.9}
```

Eksik olan yalnızca uydu başına iki sayıdır: $w^s$ ve $d^s$.

```python
import numpy as np

C = 299792458.0


def lanes(f1, f2):
    """Wide-lane and narrow-lane wavelength, factor of the wide lane, ionosphere-free factors: (19.1), (19.6), (19.7)."""
    g = f1 ** 2 - f2 ** 2
    return C / (f1 - f2), C / (f1 + f2), C * f2 / g, f1 ** 2 / g, -f2 ** 2 / g


print("                 wide lane [cm]  narrow lane [cm]  beta_WL [cm]  beta_WL / narrow lane")
for name, fa, fb in (("GPS L1, L2", 1575.42e6, 1227.60e6), ("Galileo E1, E5a", 1575.42e6, 1176.45e6), ("BeiDou B1I, B3I", 1561.098e6, 1268.52e6)):
    lw, ln, k, *_ = lanes(fa, fb)
    print(f"{name:16s} {100 * lw:14.1f} {100 * ln:17.2f} {100 * k:13.2f} {k / ln:22.3f}")
```

```text
                 wide lane [cm]  narrow lane [cm]  beta_WL [cm]  beta_WL / narrow lane
GPS L1, L2                 86.2             10.70         37.75                  3.529
Galileo E1, E5a            75.1             10.89         32.12                  2.949
BeiDou B1I, B3I           102.5             10.59         45.94                  4.336
```

## 19.3 Bir ağ bias'ları nasıl bulur

Koordinatları bilinen çok sayıda istasyon aynı iki uyduyu gözler. Her istasyonun kendi tam sayıları vardır, ama uydu bias'ları hepsi için aynıdır. O halde (19.9) ifadelerinin *kesirli kısımları* bütün istasyonlarda birbirini tutmalıdır. [Ge vd. (2008)][ge-2008] bunu, günlük gözlemlerle yapılan PPP için kullandı. Kesirli kısımların ortalaması çember üzerinde alınır, çünkü 0.98 ile 0.02 yakın komşudur. $\cos2\pi x$ ve $\sin2\pi x$ değerlerinin ortalaması alınır ve yeniden açıya çevrilir.

Bunun simülasyonunu yapıyoruz. `arc` fonksiyonu bir uydu çiftinin ölçülerini üretir (bütün büyüklükler iki uydu arasındaki farklardır): bir geometri, bir iyonosfer, dakikalarca süren kod yansımaları ve kimsenin bilmediği bias'lar içerirler. Fonksiyon ayrıca ionosphere-free ambiguity'yi de, bir filtrenin vereceği gibi `sigma_float` hatasıyla birlikte verir.

```python
f1, f2 = 1575.42e6, 1227.60e6
lam, mu = C / np.array([f1, f2]), np.array([1.0, (f1 / f2) ** 2])
lam_w, lam_n, beta_wl, a1, a2 = lanes(f1, f2)
code_bias = np.array([1.93, 3.18])                               # of the satellite pair [m], unknown to everybody
phase_bias = np.array([0.112, -0.047])


def melbourne_wuebbena(P, L):
    """Equation (19.7) in wide-lane cycles; the rows of P and L are the two frequencies."""
    return ((f1 * L[0] - f2 * L[1]) / (f1 - f2) - (f1 * P[0] + f2 * P[1]) / (f1 + f2)) / lam_w


def arc(N, minutes, sigma_float, rng):
    """Observations of a satellite pair every 30 s, and its ionosphere-free ambiguity as a filter would give it [m]."""
    n, phi = 2 * minutes + 1, np.exp(-30.0 / 300.0)
    reflection = rng.normal(size=(2, n)) * 0.35
    for k in range(1, n):                                        # correlation time 5 minutes, chapter 5
        reflection[:, k] = phi * reflection[:, k - 1] + np.sqrt(1 - phi ** 2) * reflection[:, k]
    geometry, ionosphere = 2.1e7 + 500.0 * np.arange(n), 4.0 + 0.01 * np.arange(n)
    P = geometry + mu[:, None] * ionosphere + code_bias[:, None] + reflection + rng.normal(scale=0.2, size=(2, n))
    L = geometry - mu[:, None] * ionosphere + (lam * N + phase_bias)[:, None] + rng.normal(scale=0.004, size=(2, n))
    clock = a1 * code_bias[0] + a2 * code_bias[1]                # the clock product contains the code biases, (19.3)
    A = np.mean(a1 * L[0] + a2 * L[1] - geometry - clock) + sigma_float * rng.normal()
    return P, L, A


def circular_mean(x):
    return np.arctan2(np.sin(2 * np.pi * x).mean(), np.cos(2 * np.pi * x).mean()) / (2 * np.pi)


rng = np.random.default_rng(7)
M, A = np.zeros(30), np.zeros(30)
for station in range(30):                                        # 30 stations, three hours each
    P, L, A[station] = arc(rng.integers(-40, 40, size=2), 180, 0.008, rng)
    M[station] = melbourne_wuebbena(P, L).mean()
w = circular_mean(M)                                             # wide-lane bias of the pair [cycles]
N_wl = np.round(M - w)                                           # wide lanes of the stations
narrow = (A - beta_wl * N_wl) / lam_n
d = circular_mean(narrow)                                        # narrow-lane bias of the pair [cycles]
print("first five stations, wide lane   :", (M[:5] % 1).round(2))
print("first five stations, narrow lane :", (narrow[:5] % 1).round(2))
print(f"wide-lane bias {w:.3f}, scatter {np.std(M - w - N_wl):.3f};  narrow-lane bias {d:.3f}, scatter {np.std((narrow - d + 0.5) % 1):.3f} cycles")
```

```text
first five stations, wide lane   : [0.1  0.93 0.96 0.02 0.97]
first five stations, narrow lane : [0.45 0.3  0.33 0.44 0.36]
wide-lane bias -0.075, scatter 0.057;  narrow-lane bias 0.417, scatter 0.057 cycles
```

İstasyonların tam sayılarının hepsi farklıdır, ama kesirli kısımlar çevrimin yüzde birkaçı düzeyinde birbirini tutar (0.97 ile 0.02 çember üzerinde komşudur). Bunların 30 istasyondan alınan ortalaması, çevrimin yaklaşık yüzde biri kadar bir belirsizlikle bilinir.

Gerçek bir ağda çok sayıda uydu ve her istasyon için bir alıcı bias'ı vardır; bunların birlikte belirlenmesi gerekir. Bu, dönüşümlü olarak ya da tek bir en küçük kareler dengelemesiyle yapılır. Sonucun üç özelliği önemlidir.

* **Ortak bir sabit serbesttir.** Bütün $w^s$ değerleri 0.1 büyür ve bütün $w_r$ değerleri 0.1 küçülürse hiçbir şey değişmez. Bias'lardan biri ya da toplamları sıfır alınır. Kullanıcı bunu fark etmez, çünkü uydular arasındaki farklar bundan etkilenmez.
* **Tam sayılar serbesttir.** Tam sayılar ters yönde değiştirilirse bir bias tam çevrimler kadar değiştirilebilir.
* **İki bias birbirine aittir.** $w^s$ bir çevrim değiştirilirse $N_{WL}$ değeri $-1$ kadar değişir ve (19.9) denklemlerinin ikincisinde $d^s$ bias'ı $\beta_{WL}$ kadar değişir; bu ise tam sayıda narrow-lane *değildir* (GPS için 3.53). Bu yüzden bir kaynağın wide-lane bias'ları başka bir kaynağın narrow-lane bias'ları veya saatleriyle birleştirilmemelidir.

Bias'lar ne kadar kararlıdır? GPS uydularının wide-lane bias'ları günler boyunca neredeyse hiç değişmez. Narrow-lane bias'ları $\beta^s_{IF}-b^s_{IF}$ farkını ve buna ek olarak saatlerdeki bütün hataları içerir. Ağın saatleri gerçel sayı ambiguity'lerle hesaplanmışsa faza göre santimetrelerce sürüklenirler ve narrow-lane bias'larının aşağı yukarı çeyrek saatte bir güncellenmesi gerekir ([Ge vd., 2008][ge-2008]). Ağ kendi ambiguity'lerini çözer ve saatleri onlarla hesaplarsa bu sürüklenme kaybolur ve günde bir değer yeter ([Schaer vd., 2021][schaer-2021]).

## 19.4 Aynı bilgiyi iletmenin dört yolu

Literatürde PPP-AR için birkaç ürün vardır. Farklı görünürler, ama aynı bilgiyi içerirler.

1. **Kesirli çevrim bias'ları** (fractional cycle bias, FCB) ([Ge vd., 2008][ge-2008]). Saatler olduğu gibi kalır. Ek olarak uydu başına iki sayı yayımlanır: çevrimin kesrine indirgenmiş $w^s$ ve $d^s$.
2. **Tam sayı saatleri** (integer recovery clocks) ([Laurichesse vd., 2009][laurichesse-2009]). Narrow-lane bias'ı saatin içine taşınır: yayımlanan saat, metre cinsinden, (19.3) saati eksi $d^s$ değeridir. Bu saatle (19.4) ambiguity'lerinde artık hiçbir uydu bias'ı kalmaz. Wide-lane bias'ı yine ayrıca yayımlanır. Saat artık koda tam uymaz, ama birkaç santimetrelik bu hata kodun gürültüsü yanında küçüktür.
3. **Ayrık saatler** (decoupled clocks) ([Collins vd., 2010][collins-2010]). Kod ve faz ayrı saatler alır; bu hem uydu hem alıcı için böyledir. Faz saati faz bias'larını, kod saati kod bias'larını içerir.
4. **Sinyale özgü bias'lar** (observable-specific bias, OSB) ([Schaer vd., 2021][schaer-2021]; [Geng vd., 2022b][geng-2022b]). Her uydunun her sinyali için, ölçüden çıkarılacak bir düzeltme yayımlanır: `C1C`, `C2W`, `L1C`, `L2W` ve benzerleri. Kullanıcı her ölçüyü düzeltir; bias'ların nasıl bulunduğunu bilmesi gerekmez.

**Neden eşdeğerdirler.** Bir uydu ve iki frekans için beş sayı vardır: saat ve dört bias, yani $b_1,b_2,\beta_1,\beta_2$. Bu beş sayıda yapılan iki değişikliği hiçbir kullanıcı fark edemez.

* *Saat ve bias'lar:* uydu saatine (metre cinsinden) ve dört bias'ın hepsine $\delta$ ekleyin. (18.1) gözlem denklemlerinde saatin işareti eksi, bias'larınki artıdır; bu yüzden $\delta$ yok olur.
* *İyonosfer ve bias'lar:* kod bias'larına $\mu_jg$, faz bias'larına $-\mu_jg$ ekleyin. Bu, tam olarak ek bir $g$ iyonosfer gecikmesi gibi görünür. Ionosphere-free kombinasyonda ve Melbourne-Wübbena kombinasyonunda yok olur.

Beş sayıdan iki serbest yön çıkarılırsa üç kalır: ionosphere-free kodun saati, $w^s$ ve $d^s$. PPP-AR'a gereken bu üçüdür ve dört ürünün her biri bunları içerir. Kabuller yalnızca bunların nereye yazılacağını belirler. OSB'lerde örneğin kod bias'larının ionosphere-free kombinasyonunun sıfır olması (saat koda aittir) ve kod bias'larının farkının uydunun DCB'si olması istenir ([Schaer, 2018][schaer-2018], 6.3.3 kısmı). $w^s$ ve $d^s$ ile birlikte bunlar, dört bias için dört doğrusal denklemdir:

```math
\begin{aligned}
\alpha_1b_1+\alpha_2b_2&=0,& b_1-b_2&=\mathrm{DCB},\\
\frac{f_1\beta_1-f_2\beta_2}{f_1-f_2}-\frac{f_1b_1+f_2b_2}{f_1+f_2}&=\lambda_{WL}w^s,& \alpha_1\beta_1+\alpha_2\beta_2&=d^s .
\end{aligned} \tag{19.10}
```

```python
def signal_biases(w, d, dcb):
    """OSBs of C1, C2, L1, L2 [m] from the wide-lane and narrow-lane biases [cycles], equation (19.10)."""
    rows = np.array([[a1, a2, 0, 0], [1, -1, 0, 0],
                     [-f1 / (f1 + f2), -f2 / (f1 + f2), f1 / (f1 - f2), -f2 / (f1 - f2)], [0, 0, a1, a2]])
    return np.linalg.solve(rows, [0.0, dcb, lam_w * w, lam_n * d])


for dcb in (-1.25, 0.0):                                          # the DCB is a convention for this purpose
    print("OSB of C1, C2, L1, L2 [m]:", signal_biases(w, d, dcb).round(3))

from pygnsslab import io

osb_file = "tests/data/COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz"      # analysis centre CODE, 2024-04-09
bias = io.read_bias(osb_file)
for sat in ("G02", "G05", "G30"):
    c1, c2, l1, l2 = (bias.code_osb(sat, "C1W"), bias.code_osb(sat, "C2W"), bias.phase_osb(sat, "L1W"), bias.phase_osb(sat, "L2W"))
    print(f"{sat}: C1W {c1:6.3f}  C2W {c2:6.3f}  L1W {l1:6.3f}  L2W {l2:6.3f} m;  ionosphere-free code {a1 * c1 + a2 * c2:6.3f} m,"
          f" w = {melbourne_wuebbena([c1, c2], [l1, l2]):6.3f}, d = {(a1 * l1 + a2 * l2) / lam_n:6.3f} cycles")
```

```text
OSB of C1, C2, L1, L2 [m]: [ 1.932  3.182 -1.802 -2.997]
OSB of C1, C2, L1, L2 [m]: [0.    0.    0.13  0.185]
G02: C1W -3.512  C2W -5.784  L1W -0.136  L2W -0.229 m;  ionosphere-free code  0.000 m, w =  5.452, d =  0.074 cycles
G05: C1W -1.431  C2W -2.357  L1W  0.242  L2W  0.370 m;  ionosphere-free code  0.000 m, w =  1.886, d =  0.407 cycles
G30: C1W  2.940  C2W  4.842  L1W  0.120  L2W  0.211 m;  ionosphere-free code -0.000 m, w = -4.611, d = -0.197 cycles
```

Simülasyondaki iki OSB takımı farklıdır, ama ikisi de aynı $w$ ve $d$ değerlerini içerir. Gerçek dosyada da kod bias'larının ionosphere-free kombinasyonu, (19.10) denkleminin istediği gibi her uydu için sıfırdır: bu ürünün saatleri `C1W` ve `C2W` kodlarına aittir.

Üçüncü yol hakkında bir not daha. Kod ve faz için ayrı alıcı saatleri varsa alıcı bias'ı $d_r$, faz saatinin bir parçasıdır ve sistemin çözülebilmesi için bir ambiguity'nin tanım gereği sabitlenmesi gerekir ([Collins vd., 2010][collins-2010]). Bu, bizim referans uydumuzla aynı şeydir.

## 19.5 Birinci adım: wide-lane

**Gürültü.** (19.7) denkleminin faz kısmı hassastır. Kod kısmının gürültüsü $\sigma_P\sqrt{f_1^2+f_2^2}/(f_1+f_2)=0.71\sigma_P$ kadardır. $\sigma_P=0.3$ m için bu, zenitte 21 cm ya da 0.25 çevrim eder; alçak uydularda bunun birkaç katıdır. Tek bir epok yetmez. Bütün bir arkın ortalaması gerekir.

**Ortalama alma süresi.** Hatalar birbirinden bağımsız olsaydı 20 epok, 0.25 çevrimi 0.06'ya indirirdi. Oysa yansımalar dakikalarca sürer ve yalnızca *bağımsız* değerlerin sayısı önemlidir. [4. bölümdeki](04-least-squares.md) (4.26) denklemine göre bu sayı yaklaşık olarak, toplam sürenin korelasyon süresinin iki katına bölümüdür: 5 dakika için, her 10 dakikada bir bağımsız değer (alıştırma 19.6).

![Yüksek ve alçak bir uydu için simülasyonla üretilmiş Melbourne-Wübbena değerlerinin ve yürüyen ortalamalarının hatası](figures/ch19-wide-lane.svg)

*Korelasyon süresi 5 dakika olan simülasyon. Noktalar: tek tek değerler, çizgiler: başlangıçtan o ana kadarki ortalama. Yüksek uydunun ortalaması bir dakika sonra güvenlidir. Alçak uydununki ise ilk altı dakikada yanlış tam sayıya yuvarlanırdı.*

pygnsslab ile dört istasyonda ölçülen değerler: 10 dakikalık ortalamalar yüksek uydularda 0.05 çevrim, alçak uydularda 0.12 çevrim hatalıdır (durumların %68'i). Yükseklik açısı 25 ile 40 derece arasındaki bir sınırı aşan uyduların wide-lane'leri bir dakika sonra çözülebilir, alçak olanlar için on dakikadan fazlası gerekir. Bunu bir kurala dönüştürmenin iki yolu vardır: hepsi için on dakika gibi sabit bir en kısa süre, ya da doğruluğu yükseklik açısına ve süreye bağlayan bir model.

**Alıcının bias'ı.** $w_r$ bir gruptaki bütün uydular için ortaktır. Ya uydular arasında fark alınır ya da bütün arkların ortak kesirli kısmı aranır: 0.00, 0.05, ..., 0.95 değerleri denenir, arkların çoğunu bir tam sayının yakınına getiren değer seçilir ve dairesel ortalamayla iyileştirilir. İkinci yöntem bütün uyduları kullanır ve tek bir referans uydunun kalitesine bağlı değildir.

**Anten düzeltmeleri.** Melbourne-Wübbena kombinasyonu geometriden bağımsızdır, ama yalnızca geometrinin iki frekansta eşit olan kısmından. İki frekanstaki faz merkezlerinin $d_1$ ve $d_2$ düzeltmeleri ([11. bölüm](11-antennas.md)) kombinasyona şöyle girer:

```math
\frac{f_1d_1-f_2d_2}{f_1-f_2}-\frac{f_1d_1+f_2d_2}{f_1+f_2}=\frac{2f_1f_2}{f_1^2-f_2^2}\,(d_1-d_2)=3.97\,(d_1-d_2)\quad\text{L1, L2 için}. \tag{19.11}
```

L1 ile L2 faz merkezleri arasındaki 2 cm'lik fark 8 cm olur; bu, bir wide-lane çevriminin neredeyse onda biridir ve yükseklik açısıyla değişir. Ortalama almadan önce düzeltilmelidir.

## 19.6 İkinci adım: narrow-lane

$N_{WL}$ bilinince (19.9) denklemlerinin ikincisi gerçel sayı olan bir $N_1$ verir. Bunun hassasiyeti, filtredeki ionosphere-free ambiguity'nin hassasiyetidir: 1 cm 0.09 çevrim, 2.7 cm çeyrek çevrim eder. İşte burada filtrenin zamana ihtiyacı vardır. Melbourne-Wübbena kombinasyonu geometriye bağlı değildir, ionosphere-free ambiguity ise bağlıdır. Bu ambiguity ancak uydular yer değiştirdikten sonra hassaslaşır ([15. bölüm](15-precise-point-positioning.md)).

Ne var ki ambiguity'ler aralarında yüksek korelasyonludur, çünkü konumun, saatin ve zenit gecikmesinin belirsizliğini paylaşırlar. Bu yüzden [17. bölümün](17-integer-ambiguities.md) yöntemleri bütün narrow-lane'lerin vektörüne uygulanır: dekorelasyon, arama ([Teunissen, 1995][teunissen-1995]), ratio test, kısmi çözüm. Tam sayılar, tek tek standart sapmalar daha çevrimin onda birkaçı iken bulunur.

**Ya bir wide-lane yanlışsa?** Diyelim ki $N_{WL}$ yerine $N_{WL}+1$ aldık. O zaman narrow-lane $-\beta_{WL}/\lambda_{NL}$ kadar değişir; 19.2 kısmındaki tablonun son sütununa bakın. GPS L1/L2 için bu $-3.529$ olur. Kesirli kısım 0.47 olur, yani tam iki tam sayının ortasına düşer. Float çözüm iyileşir iyileşmez hata fark edilir. Galileo E1/E5a için değer $-2.949$ olur, bir tam sayıdan yalnızca 0.05 uzaktadır. Burada yanlış bir wide-lane'i yanlış bir narrow-lane izler ve ortada kuşku uyandıracak pek bir şey görünmez. İyi haber şu ki konum bundan pek zarar görmez: $\lambda_{NL}N_1+\beta_{WL}N_{WL}$ ionosphere-free ambiguity'si yalnızca $0.051\times10.9$ cm $=5.6$ mm değişir. BeiDou B1I/B3I için kesir 0.34'tür.

## 19.7 İki adım sayılarla

Şimdi bir kullanıcı, 19.3 kısmındaki iki uyduyu 30 dakika boyunca gözlüyor. Filtresi ambiguity'yi 12 mm belirsizlikle veriyor. $w$ ve $d$ değerlerini ağdan alıyor.

```python
rng = np.random.default_rng(11)
P, L, A_float = arc(np.array([23, -14]), 30, 0.012, rng)
series = melbourne_wuebbena(P, L)
print("minutes   mean of the Melbourne-Wuebbena values   minus the bias w")
for minutes in (1, 5, 10, 20, 30):
    print(f"{minutes:7d} {series[:2 * minutes + 1].mean():26.3f} {series[:2 * minutes + 1].mean() - w:25.3f}")
N_wl = np.round(series.mean() - w)

n1 = (A_float - beta_wl * N_wl) / lam_n
N_1 = np.round(n1 - d)
A_fixed = lam_n * (N_1 + d) + beta_wl * N_wl
truth = lam_n * 23 + beta_wl * 37 + a1 * (phase_bias[0] - code_bias[0]) + a2 * (phase_bias[1] - code_bias[1])
print(f"float ambiguity {A_float:.4f} m;  minus beta_WL * {N_wl:.0f}, in narrow lanes: {n1:.3f};  minus d: {n1 - d:.3f}  ->  {N_1:.0f}")
print(f"error of the ambiguity: float {1000 * (A_float - truth):.1f} mm, fixed {1000 * (A_fixed - truth):.1f} mm")
print(f"with the wrong wide lane {N_wl + 1:.0f}: {(A_float - beta_wl * (N_wl + 1)) / lam_n - d:.3f}")

osb = signal_biases(w, d, dcb=-1.25)
corrected = melbourne_wuebbena(P - osb[:2, None], L - osb[2:, None]).mean()
print(f"the same with signal biases: wide lane {corrected:.3f}, narrow lane {(A_float - a1 * osb[2] - a2 * osb[3] - beta_wl * N_wl) / lam_n:.3f}")
```

```text
minutes   mean of the Melbourne-Wuebbena values   minus the bias w
      1                     34.712                    34.788
      5                     34.754                    34.829
     10                     34.663                    34.738
     20                     34.834                    34.910
     30                     34.866                    34.941
float ambiguity 16.7694 m;  minus beta_WL * 35, in narrow lanes: 33.263;  minus d: 32.846  ->  33
error of the ambiguity: float -17.3 mm, fixed -0.8 mm
with the wrong wide lane 36: 29.317
the same with signal biases: wide lane 34.941, narrow lane 32.846
```

Bias'lar olmasaydı kullanıcı 34.87 ve 33.26 görürdü. İkinci sayı bir tam sayıdan uzaktır; birincinin şans eseri doğru olduğunu ise ona hiçbir şey söylemezdi. Bias'larla değerler 34.94 ve 32.85 olur. Narrow-lane'de kalan 0.15, float çözümün hatasıdır. Float değer 17 mm hatalı olduğu halde fixed ambiguity milimetresine kadar doğrudur.

Tam sayıların kendisine bakın: 35 ve 33. Simülasyon $N_1=23$ ve $N_2=-14$ kullandı; "gerçek" değerler 37 ve 23 olmalıydı. Bu bir hata değildir. Ağ, bias'larını başka tam çevrimlerle seçmiştir ve (19.9), anlamı olanın yalnızca tam sayılarla bias'ların toplamı olduğunu gösterir. Konuma gereken, metre cinsinden ambiguity'dir ve o doğrudur. Son satır 19.4 kısmındaki eşdeğerliği gösterir: ölçülerinden sinyal bias'larını çıkaran kullanıcı aynı iki sayıyı bulur.

## 19.8 Üçüncü adım: fixed çözüm

Artık $\nabla N_1$ kombinasyonlarının, ya da testi geçen dönüştürülmüş kombinasyonların tam sayıları biliniyor. Filtrenin konum, saat, zenit gecikmesi ve bütün ambiguity'lerden oluşan float durumu, (17.11) denklemiyle bu tam sayılara koşullandırılır: $\mathbf C$ matrisinin her satırı iki ambiguity durumunun $\lambda_{NL}$ ile bölünmüş farkını, $\mathbf c$ ise tam sayıları, bilinen $\beta_{WL}\nabla N_{WL}/\lambda_{NL}$ kısımlarını ve bias'ları içerir. (Ölçüler OSB'lerle düzeltilmişse bias'lar zaten gitmiştir.)

**Neden filtreye söylemiyoruz?** Tam sayıları gürültüsüz ölçüler olarak filtreye geri vermek çekici gelebilir. O zaman sonraki bütün epoklar hassas olurdu. Ama biri yanlışsa sonraki bütün epoklar da yanlış olur ve filtre kendinden o kadar emindir ki bu kez doğru ölçüleri reddeder. Bunun yerine her epokta fixed çözüm float durumdan yeniden türetilir ve filtreye dokunulmaz. O zaman yanlış bir karar tek bir epoku etkiler ve sonraki, daha iyi bir float çözüm onu kendiliğinden düzeltir. Bedeli epok başına bir tam sayı aramasıdır; bu da milisaniyeler sürer. pygnsslab böyle çalışır. Bir ara yol, kabul edilen son çözümün tam sayılarını, arklar sürdükçe ve float çözüm onlarla çelişmedikçe filtrenin dışında *tutmaktır* (hold). Böylece testin kıl payı başarısız olduğu epoklar atlatılır.

**Statik oturumlar.** Tek bir noktadaki oturumun sonunda çok sayıda ark vardır: batmış uydular ve kesintiye uğramış arklar. Ambiguity'leri filtrede sabit olarak kalırsa hepsi en sonda, tamamlanmış arkların wide-lane'leriyle birlikte çözülebilir. Sonuçtaki konum o zaman oturumun bütün tam sayılarına dayanır. İki uydu sistemiyle tam bir günde bunlar 13 istasyonda 56 ile 382 arasında ambiguity ediyordu (pygnsslab ile ölçülmüştür).

**Yumuşatılmış çözümler.** Verileri sonradan işlenen hareketli bir alıcı için smoother (geriye doğru yumuşatma; [5. bölüm](05-kalman-filter.md)), her epokta öncesindeki ve sonrasındaki verileri içeren bir float durum verir. Bunun ambiguity'leri arkın başında da sonundaki kadar hassastır. Tam sayılar bu durumlardan çözülünce, ileri yöndeki filtrenin henüz yakınsamakta olduğu epoklar da fixed olur.

## 19.9 Aynısı gerçek veriyle

Depoda ZIMM istasyonunun üç saatlik GPS verisi ve CODE'un o güne ait ürünleri bulunur ([Dach vd., 2026][dach-2026]). pygnsslab'ın PPP hesap motorunu ambiguity çözümüyle çalıştırıyoruz ve on dakikadan uzun bütün arkların ambiguity'lerine bakıyoruz: önce uyduların faz bias'larıyla, sonra onlar olmadan.

```python
from pygnsslab import pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning.ppp import PPPConfig

data = "tests/data/"
solution = pipeline.ppp_files(
    io.read_rinex_obs(data + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), data + "COD0OPSFIN_20241000000_ORB_sample.SP3.gz",
    data + "COD0OPSFIN_20241000000_CLK_sample.CLK.gz", data + "igs20_sample.atx.gz", osb_file, data + "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz",
    config=PPPConfig(systems="G", mode="static", ambiguity_resolution=True, record_arcs=True),
    attitude=data + "COD0OPSFIN_20241000000_ATT_sample.OBX.gz", satellite_antex=data + "igs20_2309_satellites_sample.atx.gz")

arcs = solution.extra["arcs"]
use = np.where(arcs["mw_span"] >= 600.0)[0]
ref = np.argmax(arcs["mw_span"][use])                             # reference: the longest arc
between = lambda v: np.delete(v - v[ref], ref)                    # differences to the reference satellite
fraction = lambda v: v - np.round(v)
beta = np.array([[bias.phase_osb(arcs["satellite"][i], arcs["signals"][i][k]) for k in (1, 3)] for i in use])

wide = between(arcs["mw_mean"][use])                              # bias-corrected means of equation (19.7)
N_wl = np.round(wide)
narrow = (between(arcs["float"][use]) - beta_wl * N_wl) / lam_n      # equation (19.9)
wide_raw = wide + between((f1 * beta[:, 0] - f2 * beta[:, 1]) / (f1 - f2)) / lam_w
narrow_raw = narrow + between(a1 * beta[:, 0] + a2 * beta[:, 1]) / lam_n
rms = lambda v: np.sqrt(np.mean(fraction(v) ** 2))
print("arcs:", wide.size, "  RMS distance from an integer [cycles] (0.29 would be pure chance)")
print(f"without phase biases: wide lane {rms(wide_raw):.2f}, narrow lane {rms(narrow_raw):.2f}")
print(f"with phase biases   : wide lane {rms(wide):.2f}, narrow lane {rms(narrow):.2f}")

known = np.array([4331296.7974, 567556.2244, 4633134.1571])
lat, lon, _ = (float(v) for v in ecef_to_geodetic(known))
for name, xyz in (("float", solution.info["float_final_xyz"]), ("fixed", solution.final_xyz)):
    print(f"{name} position minus known, east, north, up [mm]:", (1000 * ecef_to_enu(xyz - known, lat, lon)).round(1))
print("final ambiguities:", solution.info["final_ambiguities"]["fixed"], "of", solution.info["final_ambiguities"]["candidates"], "fixed")
```

```text
arcs: 16   RMS distance from an integer [cycles] (0.29 would be pure chance)
without phase biases: wide lane 0.31, narrow lane 0.36
with phase biases   : wide lane 0.08, narrow lane 0.05
float position minus known, east, north, up [mm]: [-5.7  0.7 11.8]
fixed position minus known, east, north, up [mm]: [-2.   1.2  9.1]
final ambiguities: 16 of 16 fixed
```

![Uydu faz bias'ları olmadan ve onlarla birlikte wide-lane ve narrow-lane ambiguity'lerin tam sayılara uzaklığı](figures/ch19-fractions.svg)

*Ölçülen değerler: ZIMM istasyonunun, bir referans uyduya göre 16 arkı. Uydu faz bias'ları olmadan (içi boş daireler) kesirli kısımlar eşit biçimde dağılır. Onlarla birlikte (noktalar) sıfırın yakınında toplanır.*

Eşit biçimde dağılmış bir sayının en yakın tam sayıya uzaklığının karesel ortalaması $\int_{-1/2}^{1/2}x^2dx=1/12$ olur; bu, standart sapma olarak 0.29 demektir. Bias'lar olmadan aşağı yukarı bu değeri, yani tam bir rastlantıyı buluyoruz. Onlarla birlikte narrow-lane'ler bir tam sayının 0.1 çevrim, yani bir santimetre yakınındadır. Bu sayıların nelerden oluştuğunu hatırlayın: İsviçre'deki bir alıcı, bütün dünyadaki istasyonlarla Bern'de hesaplanmış yörüngeler ve saatler, anten kalibrasyonları, gelgitler, troposfer. Hepsi birbirine bir santimetreye kadar uyar, yoksa tam sayılar ortaya çıkmazdı. Yalnız GPS'in bu üç saatinden elde edilen son konumun doğu bileşeni 6 mm'den 2 mm'ye iyileşir. Yükseklik neredeyse değişmez; 19.15 kısmı bu noktaya geri dönüyor.

## 19.10 Ürünler birbiriyle tutarlı olmalıdır

Baz çözümü modelin birçok hatasını bağışlar, çünkü bunlar iki alıcıda ortaktır. PPP'nin tam sayıları ise uydudan uyduya değişen ve bir iki santimetreden büyük olan hiçbir şeyi bağışlamaz. En önemli sorun kaynakları şunlardır:

* **Farklı kaynaklardan saatler ve bias'lar.** Narrow-lane bias'ı belli bir saat ürününe göre tanımlıdır. Başka bir ürünle, iki saat de mükemmel olsa bile ambiguity'ler kesirli çıkar. Wide-lane ve narrow-lane bias'ları için de aynısı geçerlidir (19.3 kısmı).
* **Uyduların anten ofsetleri.** Saatler, faz merkezi ofsetinin belli değerleriyle hesaplanmıştır. Kullanıcı başka değerler alırsa fark her uzaklığa girer. Dünya doğrultusunda $\delta z$ kadar yanlış bir ofset, uzaklığı $\delta z\cos\eta$ kadar değiştirir; buradaki nadir açısı $\eta$ en çok 14° olur. Bu, uydu başına neredeyse bir sabittir: float ambiguity'nin içinde gizlenir ve float çözüme zararı yoktur. Tam sayılar için ise bir bias'tır. Örnek: anten dosyasının iki sürümü arasında bir GPS uydusunun (G28) ofseti 27 mm değiştirildi. Bu, 0.25 narrow-lane çevrimi eder. En yeni dosya değil, ürünün hazırlandığı dönemin dosyası kullanılmalıdır ([Kouba, 2015][kouba-2015], 5.3.3 kısmı).
* **Uyduların duruşu.** Wind-up ve anten ofseti uydunun yönelimine bağlıdır. Dünya'nın gölgesinde ve gölgeye yakın yerlerde uydular basit modele uymaz ([11. bölüm](11-antennas.md)). Kullanıcı ile analiz merkezi farklı yaw açıları varsayarsa wind-up farklı olur. 90°'lik bir fark iki frekansta da çeyrek çevrim eder: $0.25\lambda_{NL}=2.7$ cm. Bu yüzden analiz merkezleri kullandıkları duruşu yayımlar ([Loyer vd., 2021][loyer-2021]).
* **İki lane'de de düzeltme.** Anten düzeltmeleri Melbourne-Wübbena kombinasyonuna da uygulanmalıdır, bkz. (19.11).
* **İşaret.** SINEX-BIAS formatının kabulüne göre bias ölçüden *çıkarılır* ([Schaer, 2018][schaer-2018]). Yanlış işaretle hiçbir şey tutmaz ve bu, yukarıdaki gibi bir şekilde hemen görülür.

## 19.11 Hangi sinyaller aynı bias'ı paylaşır

Bir alıcı örneğin faz olarak `L1C` veya `L1W`, kod olarak `C1C` veya `C1W` verir. Bir ürün bu sinyallerin bazıları için bias içerir, ama her zaman hepsi için değil. İki kural işe yarar, bir de uyarı var.

* **Aynı frekansın fazları birbirine hizalıdır.** RINEX 3'ün kabulüne göre ([Romero, 2020][romero-2020], 5.2.12 kısmı) bir taşıyıcının izleme modları arasındaki bilinen çeyrek çevrimlik kaymalar giderilir ([6. bölüm](06-signals.md)). Analiz merkezleri bir bandın bütün modları için aynı faz bias'ını yayımlar. Bu yüzden `L1W` bias'ı `L1C` için kullanılabilir.
* **Kodlar farklı sinyallerdir.** GPS'in `C1C` ve `C1W` kodları birkaç nanosaniyeye kadar, yani bir metre kadar farklıdır ([Kouba, 2015][kouba-2015], 5.3.4 kısmı). L1 kodunda bir metre, wide-lane'i 0.65 çevrim değiştirir. Bir kod bias'ının yerine yalnızca *aynı sinyalin başka bir bileşeninin* bias'ı konabilir; Galileo E1'in veri ve pilot kanalları (`C1B`, `C1C`, `C1X`) buna örnektir.
* **Alıcılar grup oluşturur.** Alıcı bias'ları $w_r$ ve $d_r$, alıcının kullandığı sinyallere bağlıdır. Fark yalnızca aynı biçimde izlenen uydular arasında alınabilir. Alıcı eski uydularda `L2W`, yeni uydularda `L2X` kullanıyorsa bir uydu sistemini gruplara böler ve her grup, referansı için bir ambiguity yitirir. Biraz daha az gürültülü bir başkası bulunsa bile bütün uydular için tek bir sinyal kullanmak daha iyidir.

Bunun ne kadar önemli olduğu pygnsslab ile üç istasyonda ölçüldü: yalnız `L1W` ve `L2W` içeren bir merkezin ürünleriyle fixed epokların payı, adların birebir aynı olması istendiğinde %0, yukarıdaki kurallar uygulandığında %89 oldu. İki yolun da çalıştığı yerlerde koordinatlar gürültü düzeyinde aynıydı.

## 19.12 Üç frekans

GPS, Galileo ve BeiDou üç veya daha çok frekansta yayın yapar. Her frekans çiftinin kendi wide-lane'i vardır. Birbirine yakın frekanslarda dalga boyu çok uzun olur:

```python
print("pair                     wavelength [m]   noise of one epoch [cycles]")
for name, fa, fb in (("extra-wide  L2 - L5  ", 1227.60e6, 1176.45e6), ("wide        L1 - L2  ", 1575.42e6, 1227.60e6), ("wide        L1 - L5  ", 1575.42e6, 1176.45e6),
                     ("extra-wide  E5b - E5a", 1207.14e6, 1176.45e6), ("wide        E1 - E5a ", 1575.42e6, 1176.45e6)):
    wavelength = C / (fa - fb)
    code = 0.3 * np.hypot(fa, fb) / (fa + fb)                     # code 0.3 m, phase 3 mm
    phase = 0.003 * np.hypot(fa, fb) / (fa - fb)
    print(f"{name} {wavelength:14.2f} {np.hypot(code, phase) / wavelength:21.3f}")
```

```text
pair                     wavelength [m]   noise of one epoch [cycles]
extra-wide  L2 - L5             5.86                 0.040
wide        L1 - L2             0.86                 0.249
wide        L1 - L5             0.75                 0.286
extra-wide  E5b - E5a           9.77                 0.027
wide        E1 - E5a            0.75                 0.286
```

**Extra-wide-lane**'in gürültüsü çevrimin yüzde birkaçı kadardır ve tek bir epoktan çözülebilir. Alışılmış basamaklar şöyledir: extra-wide-lane, wide-lane, narrow-lane; her biri bir öncekinin yardımıyla çözülür ([Geng ve Bock, 2013][geng-bock-2013]).

Üç frekansın bekleme sorununu çözmesi beklenebilir. Bunu ancak kısmen yapar. Çözülmüş bir extra-wide-lane, ambiguity'si olmayan bir uzaklıktır; ama gürültüsü fazınkinin $\sqrt{f_2^2+f_5^2}/(f_2-f_5)=33$ katı, yani yaklaşık 10 cm'dir ve iyonosferi içerir. Bu, koddan iyidir, ama 11 cm'lik narrow-lane'ler arasında karar vermeye yetmez. Son adım için yine ya geometrinin değişmesi ya da iyonosferin bilinmesi gerekir. İki ve üç frekanslı, uncombined PPP ile yaptığımız denemelerde ([16. bölüm](16-uncombined-ppp.md)) üçüncü frekans ilk fixed çözüme kadar geçen süreyi kısaltmadı (iki frekansla 12.8 dakika, üç frekansla 15.3 dakika).

**Uncombined işleme**, lane'leri bir reçete olarak gereksiz kılar. Filtre her uydu *ve her frekans* için bir ambiguity'yi, ayrıca iyonosfer gecikmelerini bilinmeyen olarak taşırsa bütün tam sayılar tek bir vektöre girer; [17. bölümdeki](17-integer-ambiguities.md) Z dönüşümü wide-lane'leri, extra-wide-lane'leri ve daha iyi bütün kombinasyonları kendiliğinden bulur. Ölçüler her sinyalin OSB'siyle düzeltilir ([Geng vd., 2022b][geng-2022b]) ve aynı gruptaki uydular arasındaki farkların $\lambda_j$ ile bölümü, tam olarak bir bazdaki gibi tam sayıdır.

## 19.13 İlk fixed çözüme ne kadar var?

Başlangıçtan ilk fixed çözüme kadar geçen süreye **time to first fix** (ilk fix süresi) denir. Onu ne belirler?

1. **Geometrinin değişmesi.** Asıl neden budur. Uydular yer değiştirmedikçe konum, zenit gecikmesi ve ambiguity'ler birbirinden ayrılamaz ([15. bölüm](15-precise-point-positioning.md)). Daha yüksek bir ölçü sıklığının pek yararı olmaz.
2. **Uyduların ve uydu sistemlerinin sayısı.** Her uydu bir yeni ambiguity, ama her epokta iki ölçü getirir.
3. **Kod.** Gürültüsü ve yansımaları, wide-lane'ler ve float çözümün başlangıcı üzerinde belirleyicidir.
4. **Kurallar.** Wide-lane'ler için en kısa süre, ratio test için sıkı bir eşik ve kısmi bir takımın iyi bir konum vermesi koşulu, güvenlik uğruna fixed çözümü geciktirir.
5. **İyonosfer hakkında bilinenler.** Gecikmeler birkaç santimetreye kadar bilinseydi iki veya üç frekans tam sayıları çok daha hızlı belirlerdi.

Şekil, hareketli bir alıcı için veri kullanılmadan, bir modelle hesaplanan başarı oranını gösterir.

![Gözlem süresine göre PPP ambiguity'lerinin başarı oranı](figures/ch19-success.svg)

*Simülasyon: hareketli bir alıcının bütün ambiguity'leri için bootstrapping başarı oranı (iki frekans, iyonosfer gecikmeleri kestirilir, yedi başlangıç anının medyanı). Düz çizgiler: iyonosfer bilinmiyor. Kesikli çizgiler: iyonosfer, bölgesel bir ağın sağlayabileceği gibi 5 cm'ye ve 2 cm'ye kadar biliniyorken GPS ve Galileo.*

Bu simülasyonda %99'a GPS ile 24 dakika, GPS ve Galileo ile 11.5 dakika sonra ulaşılır. pygnsslab ile ölçülen değerler, filtrenin sıfırdan başladığı bir saatlik oturumlar için şöyledir (sekiz istasyondan 192 oturum):

| | GPS | GPS ve Galileo |
|---|---:|---:|
| ilk fixed epok, medyan / oturumların %90'ı | 23 / 40 min | 10 / 23 min |
| ilk 30 dakikadan sonraki fixed epoklar | %88 | %98 |
| fixed epokların yatay RMS'i | 8.9 mm | 7.5 mm |
| aynı epoklarda float çözümün yatay RMS'i | 80 mm | 56 mm |
| 5 cm'den fazla sapan fixed epoklar | 7 / 12 739 | 10 / 17 540 |

Başka kurallarla (ambiguity sayısına bağlı bir ratio eşiği, tam sayıların tutulması, wide-lane'lerin doğruluklarına göre çözülmesi) ve üçüncü sistem olarak BeiDou-3 ile medyan, bir kinematik denemede 6 dakikaya indi. Ama çalışma bunun bedelini de gösterir: yalnız GPS ve Galileo ile aynı kurallar, temkinli kuralların dört katı kadar yanlış epok verdi: 9 yerine 37. Erken fix ile güvenli fix birbirine zıt amaçlardır.

## 19.14 Yanlış fix'ler

[17. bölümün](17-integer-ambiguities.md) yanlış tam sayılar hakkında söylediği her şey burada da geçerlidir. Buna iki ek yapıyoruz.

* **PPP'nin float çözümünde daha çok sistematik hata vardır.** Yörüngeler, saatler ve troposfer bir farkla küçültülmez. Saatlerce süren ölçüden sonra ambiguity'lerin formal standart sapmaları gereğinden çok daha küçüktür. O zaman bias'lı tek bir ambiguity, görünüşte kesin biçimde yanlış tam sayıya yuvarlanabilir ve öbürlerini de peşinden sürükler. Bir istasyonun 24 saatlik çözümlerinde bu, bir saate varan sürelerle yaşandı ve yüksekliği, ratio değeri mükemmelken 19 cm'ye kadar kaydırdı. Bunu ortaya çıkaran *misfit* (17.31), yani tam sayı başına değişimlerin ağırlıklı kareler toplamı oldu: doğru fix'lerde 87'ye kadar, yanlış olanlarda 476 ve üzeri.
* **Yükseklik ve troposfer.** En olası yanlış tam sayı takımları, yükseklik ile zenit gecikmesinin birlikte değişmesine benzeyenlerdir. Bu yüzden PPP'deki yanlış fix'ler çoğunlukla yükseklikte kendini gösterir.

Kullanıcı ne yapabilir? Float ve fixed epoklar arasındaki sıçramalara bakın. Bir fix'ten önceki ve sonraki zenit gecikmesini karşılaştırın. Sonradan işlemede ileri yönlü çözümü yumuşatılmış çözümle karşılaştırın. Ve "fixed" sözcüğünü bir doğruluk belgesi saymayın.

## 19.15 Tam sayılar ne kazandırır

pygnsslab ile ölçülen değerler: sekiz istasyonun bir günlük verisinden statik oturumlar, CODE ürünleri, GPS ve Galileo; CODE koordinatlarına göre milimetre cinsinden RMS.

| oturum | fixed | float, doğu / kuzey / yukarı | fixed, doğu / kuzey / yukarı |
|---|---:|---:|---:|
| 30 min | %96 | 30.8 / 13.8 / 31.4 | 4.0 / 4.0 / 15.3 |
| 1 h | %100 | 17.8 / 7.4 / 19.1 | 3.4 / 3.2 / 13.0 |
| 2 h | %100 | 8.6 / 4.3 / 12.4 | 3.0 / 2.6 / 10.6 |
| 24 h | %100 | 1.9 / 0.9 / 4.3 | 0.6 / 1.0 / 5.1 |

* **En çok kısa oturumlar kazanır.** Tam sayılarla yarım saatlik bir oturum, yatayda, tam sayılar olmadan saatlerce süren bir oturum kadar iyidir.
* **En çok doğu bileşeni kazanır.** Uydular başlıca kuzey-güney yönünde hareket eder; bu yüzden float ambiguity'lerin en çok bulanıklaştırdığı bileşen doğudur ([15. bölüm](15-precise-point-positioning.md)). Tam sayılarla bu zayıflık ortadan kalkar ([Ge vd., 2008][ge-2008]).
* **Uzun oturumların yüksekliği hiçbir şey kazanmaz.** Onu sınırlayan ambiguity'ler değil, troposfer ve antenlerdir. Hatta biraz kötüleşebilir: float ambiguity'ler, fixed olanların soğuramayacağı bazı model hatalarını soğurur.

Bütün bir gün boyunca hareket halindeki bir alıcıda fixed epokların RMS'i doğuda ve kuzeyde 4 ila 8 mm (tropik bölgedeki bir istasyonda 9 mm), yükseklikte 12 ile 26 mm arasındadır. Şehirde durum farklıdır. Bir araç sürüşünde iki kesinti arasındaki süre çoğu kez bir dakikayı pek geçmedi ve yumuşatılmış çözüm bile epokların ancak üçte birini çözebildi.

## 19.16 PPP-RTK

19.13 kısmındaki şeklin eğrilerini karşılaştırın. İyonosfer 2 cm'ye kadar bilindiğinde tam sayılar bir iki dakika içinde bulunur. Bu bilgi nereden gelebilir? Bölgedeki bir istasyon ağından: bu ağ kendi ambiguity'lerini çözer, sonra uydularının iyonosfer gecikmelerini bir iki santimetreye kadar bilir. Bunları troposferle birlikte ek düzeltmeler olarak yayımlar. Kullanıcı da onları, [18. bölümdeki](18-baselines.md) ağırlıklı iyonosferde olduğu gibi, standart sapmalı ölçüler olarak filtreye koyar. Buna **PPP-RTK** denir: PPP'nin parametreleri ve RTK'nın hızı ([Wübbena vd., 2005][wubbena-2005]; [Odijk vd., 2016][odijk-2016]).

Demek ki son üç bölümün yöntemleri birbirinin rakibi değil, tek bir ailenin üyeleridir. Aralarındaki fark, neyin önceden bilindiğidir.

| | uydu bias'ları | iyonosfer | ilk fix |
|---|---|---|---|
| PPP | bilinmiyor | bilinmiyor | yok, yalnız yakınsama |
| PPP-AR | küresel bir ağdan | bilinmiyor | 10 dakika kadar |
| PPP-RTK | bir ağdan | bölgesel bir ağdan | saniyelerden birkaç dakikaya kadar |
| kısa baz | yok olur | yok olur | saniyeler |

(Süreler yalnızca büyüklük mertebesidir.) [21. bölüm](21-network-rtk.md) aynı geçişe bazların tarafından bakar.

## 19.17 Sık yapılan hatalar

* **Farklı merkezlerin ürünlerini** ya da farklı günlerin saatlerini ve bias'larını bir arada kullanmak.
* **En yeni anten dosyasını** eski ürünlerle kullanmak.
* **Kesirli kısımların ortalamasını çemberi hesaba katmadan almak.** 0.98 ile 0.02'nin ortalaması 0.50 değil, 0.00'dır.
* **Wide-lane'leri çok erken çözmek.** GPS'te yanlış bir wide-lane narrow-lane'i engeller, Galileo'da ise fark edilmez.
* **İzleme modlarını** aynı uydu grubunda karıştırmak.
* **Faz bias'larını düzeltip kod bias'larını düzeltmemek.** Wide-lane bias'ı (19.8) ikisini de içerir.
* **Üç frekansın anında santimetre verdiğine inanmak.** İyonosfer bilgisi olmadan vermez.
* **İlk fix sürelerini, yanlış fix oranlarına bakmadan karşılaştırmak.**

## Özet

* PPP'nin ambiguity'si $A=\lambda_{NL}N_1+\beta_{WL}N_{WL}+d_r+d^s$ değeridir. Alıcı kısmı uydular arasında yok olur, uydu kısmının bilinmesi gerekir.
* Wide-lane $N_{WL}$, Melbourne-Wübbena kombinasyonunun ortalamasından bulunur: dalga boyu 86 cm, bias'ı $w^s$. Narrow-lane $N_1$, ionosphere-free ambiguity'den bulunur: dalga boyu 10.7 cm, bias'ı $d^s$.
* Bir ağ, bias'ları çok sayıda istasyonun ortak kesirli kısımlarından bulur. Uydu başına, belli bir saat ürünüyle tutarlı iki sayı yeterlidir.
* Kesirli çevrim bias'ları, tam sayı saatleri, ayrık saatler ve sinyal bias'ları aynı bilgiyi farklı yerlerde taşır.
* Float çözüm her epokta tam sayılara koşullandırılır; filtreye geri besleme yapılmaz.
* Saatler, bias'lar, anten dosyası ve duruş aynı değerlendirmeden gelmelidir. 2.7 cm, narrow-lane'in dörtte biridir.
* İlk fix süresini geometrinin değişmesi ve uydu sayısı belirler: bir uydu sistemiyle yaklaşık 20, iki sistemle 10 dakika. İyonosfer bilgisi bunu bir iki dakikaya indirir.
* Tam sayılar kısa oturumları ve yatay konumu iyileştirir, uzun oturumların yüksekliğini ise pek iyileştirmez.

## Alıştırmalar

**19.1** Galileo E1 ve E5b (1207.14 MHz) için $\lambda_{NL}$, $\lambda_{WL}$ ve $\beta_{WL}$ değerlerini türetin. Wide-lane bir çevrim yanlışsa narrow-lane ambiguity ne kadar değişir? Hata fark edilir miydi?

**19.2** Bir uydu çiftinin Melbourne-Wübbena kombinasyonunun ortalaması 12.36 çevrim, bias'ı $-0.72$ çevrimdir. Float ionosphere-free ambiguity $\nabla A=6.442$ m, bias'ı $\nabla d^s=0.031$ m'dir. $\nabla N_{WL}$ ve $\nabla N_1$ tam sayılarını ve $\nabla A$ için fixed değeri bulun (GPS L1, L2).

**19.3** Kod bias'larına $\mu_jg$, faz bias'larına $-\mu_jg$ eklendiğinde Melbourne-Wübbena kombinasyonunun değişmediğini, ionosphere-free kombinasyonların da değişmediğini gösterin.

**19.4** Bir analiz merkezi tam sayı saatleri yayımlıyor. Ionosphere-free faz için kullanıcı denklemini yazın ve kod residual'larının $d^s$ içerdiğini gösterin. $d^s$ bir narrow-lane'e indirgenmişse bu etki en çok ne kadar olabilir ve neden zararsızdır?

**19.5** Kullanıcının anten dosyası, uydu ofsetini analiz merkezininkinden 40 mm büyük veriyor. 0° ve 14° nadir açılarında uzaklıktaki değişimi hesaplayın. Etki, ambiguity'nin soğurduğu parçaya ve kalan parçaya nasıl ayrılır?

**19.6** Bir Melbourne-Wübbena serisinde tek bir değerin standart sapması 0.25 çevrim, korelasyon süresi 5 dakikadır. Ortalamanın standart sapmasının 0.10 çevrim olması için serinin ne kadar uzun olması gerektiğini (4.26) denkleminden kestirin.

**19.7** (Bilgisayar) 19.3 kısmındaki ağı 3, 10, 30 ve 100 istasyonla, her birini 50 kez yineleyin. Kestirilen bias'ların saçılması istasyon sayısına nasıl bağlıdır? $d$ aynı kalırken ağın wide-lane bias'ının yerine bir çevrim büyüğü konursa ne olur?

**19.8** (Bilgisayar) Gerçek verili örnekte bir uydunun faz bias'ını iki frekansta da 27 mm yanlış bir değerle değiştirin. Bu uydunun wide-lane ve narrow-lane değerlerine ne olur?

## Nerede kullanılıyor

* `positioning/ambiguity.py`: `WidelaneArcs` her arkın Melbourne-Wübbena değerlerinin ortalamasını alır ve doğruluğunu modeller, `_receiver_wl_bias` ortak kesri bulur, `Resolver.fix` birinciden üçüncüye kadar olan adımları yürütür: `_differences_wl` (19.9) denklemlerini kurar, `_search` kesin ambiguity'leri birbiri ardınca yuvarlar ve kalanları arar, `_condition` (17.11) denklemidir. Varsayılanlar: en az 600 s uzunluğunda arklar, bir tam sayının 0.25 çevrim yakınında ve standart sapması 0.10'un altında olan wide-lane'ler, en az 4 tam sayı, `max_misfit` = 200. `ARConfig.fast()` daha erken fix için olan kuralları içerir.
* `positioning/ppp.py`: eşit sinyalli uydu grupları, Melbourne-Wübbena kombinasyonunun (19.11) çarpanıyla yapılan anten düzeltmeleri, statik oturumun sonu için saklanan arklar, yumuşatılmış durumlardan elde edilen fixed çözüm.
* `positioning/ppp_uc.py`: uncombined PPP. Frekans başına ambiguity'leri, bir bazdaki gibi `Resolver.fix_direct` ile çözülür.
* `io/bias.py`: 19.11 kısmındaki yerine koyma kurallarıyla `BiasData.find_phase_osb` ve `find_code_osb`.
* Basitleştirmeler: wide-lane'ler birlikte aranmaz, tek tek yuvarlanır. Kod bias'ları ilk epokta alınır ve bütün oturum boyunca aynı kalır. Faz bias'ları ise her epokun kendi değerleridir; bu, bazı GPS uydularının L5 bias'ını 15 dakikada bir veren ürünlerde önemlidir ([20. bölüm](20-glonass.md)).
* Kılavuz ([iki frekans](../../docs/guide/ppp-ambiguities.md), [üç frekans](../../docs/guide/ppp-uncombined.md)) ile `studies/ppp_ar_convergence` seçenekleri, kuralları ve denemeleri anlatır.

## Okuma önerileri

* [Ge vd. (2008)][ge-2008]: bir ağdan wide-lane ve narrow-lane bias'ları.
* [Laurichesse vd. (2009)][laurichesse-2009]: tam sayı saatleri (integer recovery clocks).
* [Collins vd. (2010)][collins-2010]: ayrık saatler ve ambiguity'lerin datumu.
* [Schaer vd. (2021)][schaer-2021]: CODE'un sinyal bias'ları ve tam sayı saatleri.
* [Geng vd. (2022a)][geng-2022a], [Geng vd. (2022b)][geng-2022b]: Wuhan Üniversitesi'nin bütün frekanslar için sinyal bias'ları.
* [Geng ve Bock (2013)][geng-bock-2013]: üç frekans.
* [Melbourne (1985)][melbourne-1985], [Wübbena (1985)][wubbena-1985]: kod ve fazın wide-lane kombinasyonu.
* [Odijk vd. (2016)][odijk-2016]: PPP-RTK'nın hangi parametrelerinin kestirilebildiği.

[collins-2010]: appendix-e-bibliography.md#collins-2010
[dach-2026]: appendix-e-bibliography.md#dach-2026
[ge-2008]: appendix-e-bibliography.md#ge-2008
[geng-2022a]: appendix-e-bibliography.md#geng-2022a
[geng-2022b]: appendix-e-bibliography.md#geng-2022b
[geng-bock-2013]: appendix-e-bibliography.md#geng-bock-2013
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[laurichesse-2009]: appendix-e-bibliography.md#laurichesse-2009
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[romero-2020]: appendix-e-bibliography.md#romero-2020
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[schaer-2021]: appendix-e-bibliography.md#schaer-2021
[teunissen-1995]: appendix-e-bibliography.md#teunissen-1995
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
[wubbena-2005]: appendix-e-bibliography.md#wubbena-2005
