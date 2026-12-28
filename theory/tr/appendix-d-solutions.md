# D. Alıştırmaların çözümleri

Çözümü okumadan önce alıştırmayı kendiniz deneyin. Aynı sonuca götüren başka bir yol da buradaki kadar iyidir.

## 1. bölüm

**1.1** $8\ \text{s}\cdot340\ \text{m/s}=2720$ m. Bir radyo sinyali 8 saniyede $8c=2.4\times10^6$ km, yani Ay'a olan uzaklığın yaklaşık altı katı kadar yol alır.

**1.2** $c\cdot10^{-8}\ \text{s}=3.0$ m. 1 mm için çözünürlük $10^{-3}\ \text{m}/c=3.3\times10^{-12}$ s, yani 3.3 pikosaniye olmalıdır.

**1.3** Denklemler $x^2+y^2=100$ ve $(x-21)^2+y^2=289$ biçimindedir. İkinciden birinciyi çıkarınca $-42x+441=189$ kalır, buradan $x=6$ bulunur. O zaman $y^2=100-36=64$ ve $y=\pm8$ olur. İki olasılık $(6, 8)$ ve $(6, -8)$ noktalarıdır. Bunların $(0, 20)$ noktasındaki C'ye uzaklıkları $\sqrt{36+144}=13.42$ km ve $\sqrt{36+784}=28.64$ km'dir. Doğru konum $(6, 8)$ noktasıdır.

**1.4** (1.7) ile konum A'dan $x=(157-161+20)/2=8$ km uzakta, saat hatası $(157+161-20)/2=149$ km bulunur. Bu değer $c$'ye bölününce 497 mikrosaniye eder; saat ileridir.

**1.5** $(2.162, 3.139)$ noktasından vericilere giden vektörler $(-17.162, 16.861)$, $(-2.162, 16.861)$ ve $(13.838, 8.861)$, uzunlukları 24.0588, 16.9991 ve 16.4319 km'dir. Ölçülen eksi hesaplanan değerler ($q=3.256$ ile) $-0.2728$, $-0.1381$ ve $-0.0449$ olur. Denklemler şöyledir:

```math
\begin{aligned}
0.7133\,\Delta x-0.7008\,\Delta y+\Delta q&=-0.2728\\
0.1272\,\Delta x-0.9919\,\Delta y+\Delta q&=-0.1381\\
-0.8421\,\Delta x-0.5393\,\Delta y+\Delta q&=-0.0449
\end{aligned}
```

Birinci eksi ikinci: $0.5861\Delta x+0.2911\Delta y=-0.1348$. Üçüncü eksi ikinci: $-0.9693\Delta x+0.4526\Delta y=0.0931$. Çözüm $\Delta x=-0.161$, $\Delta y=-0.139$, ardından $\Delta q=-0.255$ çıkar. Yeni değerler $(2.001, 3.000, 3.001)$ olur; programın 2. adım için yazdığı da budur.

**1.6** Matrisin satırları $(-\mathbf u_i^\top, 1)$ biçimindedir. Sıfırdan farklı bir $(\Delta\mathbf x, \Delta q)$ vektörü her $i$ için $-\mathbf u_i\cdot\Delta\mathbf x+\Delta q=0$, yani $\mathbf u_i\cdot\Delta\mathbf x=\Delta q$ koşulunu sağlıyorsa üç denklemin çözümü tek değildir. $\Delta\mathbf x$ ve $\Delta q$ sabit tutulursa bu, $\mathbf u$ düzleminde bir doğrunun denklemidir. Demek ki çözümün tek olmaması, ancak ve ancak üç birim vektörün uçları aynı doğru üzerindeyse ortaya çıkar. Bu uçlar aynı zamanda birim çember üzerindedir ve bir doğru bir çemberi en çok iki noktada keser; öyleyse vektörlerden ikisi eşit olmalıdır. Uzayda koşul, dört birim vektörün uçlarının aynı düzlemde bulunmasıdır. Bir düzlem birim küreyi bir çember boyunca keser; bu durumda dört uydu, bir eksen etrafındaki bir koninin üzerindedir, örneğin hepsi aynı yükseklik açısındadır. Bu gerçekten olur.

**1.7** (a) Konum değişmez (farklar $10^{-9}$ m mertebesindedir, yani yuvarlama hatasıdır); kestirilen saat $c\cdot10^{-6}\ \text{s}=299.79$ m büyür. (b) Konum hatası, hatanın hangi uyduda olduğuna göre 2.2 m yerine 4.6 ile 12.9 m arasında bir değer alır. Uyumsuzlukların karelerinin toplamı 0.37 m² değerinden 5.1 ile 60.8 m² arasına çıkar. Altı uydu ve dört bilinmeyen için beklenen toplam yaklaşık 2'dir, 6.0'dan büyük bir toplam ise durumların ancak %5'inde görülür ([ek A](appendix-a-mathematics.md)). Yani hata, toplamın 5.1 olduğu dördüncü uydu dışında bütün uydularda fark edilir. (c) Dört uyduyla konum hatası 13 ile 84 m arasındadır, uyumsuzlukların karelerinin toplamı ise hep sıfırdır. Dört bilinmeyenli dört denklem her zaman tam olarak sağlanabilir; ortada hiçbir denetim yoktur.

```python
import numpy as np

c = 299792458.0
sats = 1e3 * np.array([[15600.0, 7540.0, 20140.0], [18760.0, 2750.0, 18610.0], [17610.0, 14630.0, 13480.0],
                       [21130.0, -13950.0, 8110.0], [2170.0, 20590.0, 16640.0], [-3580.0, -12210.0, 23310.0]])
truth = np.array([4075580.0, 931854.0, 4801568.0])

def solve_position(s, P):
    x = np.zeros(4)
    for _ in range(10):
        rho = np.linalg.norm(s - x[:3], axis=1)
        A = np.column_stack([-(s - x[:3]) / rho[:, None], np.ones(len(s))])
        x = x + np.linalg.solve(A.T @ A, A.T @ (P - rho - x[3]))
    return x, P - np.linalg.norm(s - x[:3], axis=1) - x[3]

P = np.linalg.norm(sats - truth, axis=1) + c * 1e-3 + np.random.default_rng(1).normal(0.0, 1.0, 6)
for n in (6, 4):
    for k in range(n):
        x, v = solve_position(sats[:n], P[:n] + 10.0 * (np.arange(n) == k))
        print(f"{n} satellites, 10 m on number {k + 1}: position error {np.linalg.norm(x[:3] - truth):5.1f} m, sum of squares {v @ v:5.1f}")
```

```text
6 satellites, 10 m on number 1: position error  12.9 m, sum of squares  44.9
6 satellites, 10 m on number 2: position error  12.3 m, sum of squares  60.8
6 satellites, 10 m on number 3: position error   4.6 m, sum of squares  58.6
6 satellites, 10 m on number 4: position error  10.2 m, sum of squares   5.1
6 satellites, 10 m on number 5: position error   9.9 m, sum of squares  22.2
6 satellites, 10 m on number 6: position error   9.2 m, sum of squares  10.5
4 satellites, 10 m on number 1: position error  65.8 m, sum of squares   0.0
4 satellites, 10 m on number 2: position error  84.1 m, sum of squares   0.0
4 satellites, 10 m on number 3: position error  24.7 m, sum of squares   0.0
4 satellites, 10 m on number 4: position error  12.7 m, sum of squares   0.0
```

**1.8** Bir simülasyonda $x$, $y$ ve $z$ için standart sapmalar 1.1, 0.7 ve 2.0 m çıktı. Dünya'nın merkezine olan uzaklık 1.9 m, iki yatay yön ise 0.8 m (doğu) ve 1.2 m (kuzey) saçıldı. En zayıf bileşen yüksekliktir, ama $x$, $y$ ve $z$ sayıları bunu doğrudan göstermez. Bunların nasıl döndürüleceği [3. bölümün](03-coordinates.md) konusudur.

## 2. bölüm

**2.1** $0.5\times10^{-6}\cdot3600\ \text{s}=1800$ mikrosaniye, $c$ ile çarpınca 540 km. Bir milisaniyeye $10^{-3}/(0.5\times10^{-6})=2000$ s, yani 33 dakika sonra ulaşılır.

**2.2** GPS zamanı 18 s ileridir: 06:30:18. MJD için $y'=2026$, $m'=9$, $d=27$ alınır. Yıllardan $739\thinspace 490+506-20+5=739\thinspace 981$, aylardan $\lfloor(153\cdot9+2)/5\rfloor=275$ gelir. MJD $=739\thinspace 981+275+27-678\thinspace 882=61\thinspace 401$. Bundan 44 244 çıkarılınca 17 157 gün $=2451\cdot7+0$ kalır: GPS haftası 2451, gün 0, yani pazar. Hafta saniyesi $6\cdot3600+30\cdot60+18=23\thinspace 418$, yılın günü $365-4=361$ olur.

**2.3** 2309. hafta Nisan 2024'teydi, dolayısıyla $w_{\text a}\approx2310$ ve $(2310-285)/1024=1.98$, yuvarlanınca 2. Tam hafta numarası $285+2048=2333$ olur. Bu haftanın pazarı $6\ \text{Ocak}\ 1980+2333\cdot7$ gün, yani 22 Eylül 2024'tür. Yalnızca 1999'daki sıfırlanmayı (rollover) bilen bir alıcı 2048 yerine 1024 ekler ve 6 Şubat 2005'te başlayan 1309. haftayı gösterir.

**2.4** Uyduların dizilişi her gün $86\thinspace 400-86\thinspace 164.1=235.9$ s daha erken tekrarlanır. On günde bu 2359 s, yani 39 min 19 s eder. Yansıma yaklaşık 09:20:41'de beklenir.

**2.5** Kütle çekimi: $4.435\times10^{-3}\cdot(1.56961\times10^{-7}-3.37838\times10^{-8})=5.463\times10^{-10}$, 86 400 s ile çarpınca günde $+47.2$ mikrosaniye. Hız: $v^2=GM/r=(3670\ \text{m/s})^2$, $-v^2/(2c^2)=-7.49\times10^{-11}$: $-6.5$ mikrosaniye. Dünya'nın dönmesi: $+0.1$. Toplam: günde $+40.8$ mikrosaniye. Dönme hesaba katılmazsa (2.24), $\frac1R=\frac{3}{2r}$ olduğunda, yani $r=\frac32R=9557$ km için sıfırdır.

**2.6** $gH/c^2=9.81\cdot2000/(2.998\times10^8)^2=2.18\times10^{-13}$, 86 400 s ile çarpınca 18.9 ns. Saat bir gün boyunca bundan daha iyi olmalıdır. $10^{-14}$ kararlılığındaki bir hidrojen maseri etkiyi açıkça gösterir, $10^{-13}$ kararlılığındaki bir sezyum saati ancak ucu ucuna; kuvars saatlerin hiçbiri buna yetişemez.

**2.7** Uydu saatinin işleme hızı, (2.20) ve (2.23) denklemlerine göre $-v^2/(2c^2)-GM/(rc^2)$ artı bir sabittir. $v^2=GM(2/r-1/a_{\text{orb}})$ ile birinci terim $-\frac{GM}{c^2}\left(\frac1r-\frac{1}{2a_{\text{orb}}}\right)$ olur; ikisi birlikte $-\frac{2GM}{c^2}\cdot\frac1r$ artı bir sabit eder. Dairesel yörüngede her an $1/r=1/a_{\text{orb}}$ geçerlidir; aynı zamanda ortalama hız olan bu hızdan sapma $-\frac{2GM}{c^2}\left(\frac1r-\frac{1}{a_{\text{orb}}}\right)$ kadardır. İki etki aynı işaretlidir ve eşit katkı yapar. $1/r\approx(1+e\cos nt)/a_{\text{orb}}$ ile sapma $-\frac{2GMe}{c^2a_{\text{orb}}}\cos nt$ olur. Yerberiden (perigee) başlayarak zamana göre integrali şudur:

```math
\Delta t_{\text{rel}}=-\frac{2GM\,e}{c^2a_{\text{orb}}\,n}\sin nt=-\frac{2GM\,e}{c^2a_{\text{orb}}}\sqrt{\frac{a_{\text{orb}}^3}{GM}}\,\sin nt=-\frac{2\sqrt{GM\,a_{\text{orb}}}}{c^2}\,e\,\sin nt .
```

Bu, (2.26) denklemidir; küçük $e$ için $nt$ ve $E_{\text k}$ açıları neredeyse eşittir. GPS için genlik $2.29\times10^{-6}\ \text{s}\cdot e$ olur.

**2.8** İki sonuç arasındaki fark, yıldız zamanı olarak bir mikrosaniyeden küçüktür. GPS zamanını UTC sanmak zamanı 18 s ileri kaydırır; GMST de $18\cdot1.00274=18.05$ s, yani 0.075 derece büyür.

```python
import numpy as np
from pygnsslab import gtime

def gmst_seconds(date, ut1):                                          # equations (2.17) and (2.18)
    t_u = ((np.datetime64(date, "D") - np.datetime64("2000-01-01")).astype(int) - 0.5) / 36525
    return (24110.54841 + 8640184.812866 * t_u + 0.093104 * t_u ** 2 - 6.2e-6 * t_u ** 3 + 1.00273790935 * ut1) % 86400

largest = 0.0
for year in range(1990, 2030, 4):
    date, ut1 = f"{year}-0{1 + year % 9}-17", 4321 * (year % 19)
    epoch = gtime.utc_to_gpst(np.datetime64(date) + np.timedelta64(ut1, "s"))
    largest = max(largest, abs(gmst_seconds(date, ut1) - float(gtime.gmst(epoch)) * 86400 / (2 * np.pi)))
print("largest difference below one microsecond:", largest < 1e-6)
```

```text
largest difference below one microsecond: True
```

## 3. bölüm

**3.1** Ekvatorda $R_N=a$ olur. $\cos\varphi=1$, $\cos\lambda_g=0$, $\sin\lambda_g=1$ ile (3.7) denklemi $(0, 6\thinspace 378\thinspace 237, 0)$ m verir. Kutupta $\cos\varphi=0$ ve $R_N=a/\sqrt{1-e^2}$, dolayısıyla $Z=a(1-e^2)/\sqrt{1-e^2}=a\sqrt{1-e^2}=b$: sonuç $(0, 0, 6\thinspace 356\thinspace 752.314)$ m.

**3.2** $3\times10^{-7}$ derece $5.236\times10^{-9}$ rad eder. 60° enleminde $R_M=6383.5$ km ve $R_N\cos\varphi=3197.1$ km'dir. Farklar kuzey yönünde 33.4 mm, doğu yönünde 16.7 mm olur.

**3.3** (3.7)'den $p\cos\varphi+Z\sin\varphi=(R_N+h)\cos^2\varphi+(R_N(1-e^2)+h)\sin^2\varphi=h+R_N(1-e^2\sin^2\varphi)$ bulunur. $R_N$'nin tanımıyla son terim $a\sqrt{1-e^2\sin^2\varphi}$ olur ve formül buradan çıkar. $\cos\varphi$ ya da $\sin\varphi$ ile bölme yapılmaz, bu yüzden formül her yerde çalışır. Enlemdeki küçük bir hataya karşı da duyarsızdır: sağ tarafın $\varphi$'ye göre türevi doğru enlemde sıfırdır.

**3.4** $\cos(90^\circ-\varphi)=\sin\varphi$, $\sin(90^\circ-\varphi)=\cos\varphi$, $\cos(90^\circ+\lambda_g)=-\sin\lambda_g$ ve $\sin(90^\circ+\lambda_g)=\cos\lambda_g$ ile şu elde edilir:

```math
\begin{pmatrix}1&0&0\\0&\sin\varphi&\cos\varphi\\0&-\cos\varphi&\sin\varphi\end{pmatrix}
\begin{pmatrix}-\sin\lambda_g&\cos\lambda_g&0\\-\cos\lambda_g&-\sin\lambda_g&0\\0&0&1\end{pmatrix}
=\begin{pmatrix}-\sin\lambda_g&\cos\lambda_g&0\\-\sin\varphi\cos\lambda_g&-\sin\varphi\sin\lambda_g&\cos\varphi\\\cos\varphi\cos\lambda_g&\cos\varphi\sin\lambda_g&\sin\varphi\end{pmatrix} .
```

**3.5** $\mathbf x=(-4045.3, 4205.1, -2557.8)$ km, $\boldsymbol\omega=(7.209, 5.697, 5.929)\times10^{-9}$ rad/yıl. Vektörel çarpım yılda $(-39.5, -5.5, 53.4)$ mm verir. Yerel sistemde bu, doğuya 32.3 mm, kuzeye 58.3 mm ve yukarı sıfırdır. Hız yılda 66.6 mm'dir; 2000'den 2024'e kadar 1.6 m eder.

**3.6** Varyansların ortalaması 20.5, (3.23) içindeki kök $\sqrt{4.5^2+12^2}=12.82$ olur. Yarı eksenler $\sqrt{33.32}=5.77$ mm ve $\sqrt{7.68}=2.77$ mm'dir. Azimut $\frac12\mathrm{atan2}(24, -9)=55.3^\circ$ bulunur. 135° için (3.22) denklemi $\cos270^\circ=0$ ve $\sin270^\circ=-1$ ile $20.5-12=8.5$ mm², yani 2.9 mm verir. Konum kuzeybatı-güneydoğu doğrultusunda, güneybatı-kuzeydoğu doğrultusuna göre iki kat daha doğrudur. Büyük olasılıkla kuzeydoğuda ve güneybatıda az sayıda uydu vardır.

**3.7** $\mathbf M(t)$ ölçek ve dönme matrisi olsun; böylece $\mathbf x_2(t)=\mathbf x_1(t)+\mathbf T(t)+\mathbf M(t)\mathbf x_1(t)$ yazılır. $\Delta=t'-t$ olsun. *Önce epok:* $\mathbf x_1(t')=\mathbf x_1+\mathbf v_1\Delta$ hesaplanır, ardından $t'$ anındaki parametrelerle dönüşüm yapılır:

```math
\mathbf x_1+\mathbf v_1\Delta+\mathbf T+\dot{\mathbf T}\Delta+(\mathbf M+\dot{\mathbf M}\Delta)(\mathbf x_1+\mathbf v_1\Delta) .
```

*Önce çerçeve:* (3.31) denkleminin tamamıyla $\mathbf x_2(t)+\mathbf v_2\Delta$ şöyledir:

```math
\mathbf x_1+\mathbf T+\mathbf M\mathbf x_1+(\mathbf v_1+\dot{\mathbf T}+\dot{\mathbf M}\mathbf x_1+\mathbf M\mathbf v_1)\Delta .
```

Aradaki fark $\dot{\mathbf M}\mathbf v_1\Delta^2$ kadardır. ETRF2000, yılda 25 mm ve 14 yıl için yaklaşık $2\times10^{-5}$ mm eder. Kesin konuşmak gerekirse, istasyon bir çerçevede sabit hızla hareket ediyorsa öteki çerçevedeki hızı tam sabit değildir, çünkü çerçeveler birbirine göre döner.

**3.8** En hızlısı, yılda 75 mm'ye varan hızıyla Pasifik levhasıdır; 63° güney, 112° doğudaki bir kutup etrafında döner. Ardından yılda 70 mm ile Nazca ve Avustralya levhaları gelir. Avrasya levhası yılda en çok 28 mm'ye, Güney Amerika levhası 13 mm'ye ulaşır.

```python
import numpy as np
from pygnsslab.frames import PLATES

for name, w in sorted(PLATES.items(), key=lambda p: -np.linalg.norm(p[1])):
    speed = np.linalg.norm(w) * np.pi / 180 / 3600e3 * 6371e6
    print(f"{name}  {speed:5.1f} mm/yr   pole at latitude {np.degrees(np.arctan2(w[2], np.hypot(w[0], w[1]))):6.1f}, longitude {np.degrees(np.arctan2(w[1], w[0])):7.1f} deg")
```

```text
PCFC   74.7 mm/yr   pole at latitude  -63.0, longitude   111.6 deg
NAZC   69.9 mm/yr   pole at latitude   45.2, longitude  -101.8 deg
AUST   69.7 mm/yr   pole at latitude   32.8, longitude    38.3 deg
INDI   56.8 mm/yr   pole at latitude   51.8, longitude     0.7 deg
ARAB   56.6 mm/yr   pole at latitude   51.6, longitude    -7.4 deg
CARB   49.7 mm/yr   pole at latitude   26.8, longitude   -81.7 deg
SOMA   34.8 mm/yr   pole at latitude   50.1, longitude   -96.4 deg
AMUR   31.2 mm/yr   pole at latitude   55.9, longitude  -103.4 deg
NUBI   28.7 mm/yr   pole at latitude   50.5, longitude   -81.3 deg
EURA   28.4 mm/yr   pole at latitude   55.1, longitude   -99.3 deg
ANTA   24.5 mm/yr   pole at latitude   58.7, longitude  -130.8 deg
NOAM   20.8 mm/yr   pole at latitude   -8.4, longitude   -86.1 deg
SOAM   12.8 mm/yr   pole at latitude  -22.2, longitude  -132.8 deg
```

**3.9** Dönme çıkarılacağı yerde eklenir ya da tersi yapılır; bu yüzden hata, dönme teriminin iki katıdır: WTZR'de Nisan 2024 için $2\lVert\boldsymbol\rho_R\times\mathbf x\rVert=1.75$ m. Terim, 57.9° kuzey, 99.4° batı noktasından ve bunun tam karşısındaki noktadan geçen dönme eksenine dik doğrultudaki noktalarda en büyüktür. Oralarda hata $2\lVert\boldsymbol\rho_R\rVert\cdot6378\ \text{km}=2.04$ m'ye ulaşır, örneğin ekvatorda 9° batıda.

**3.10** (3.40) ile $k=0.9996 (1+\frac12(90/6371)^2)=0.9996997$ bulunur. Elipsoide indirgemenin katkısı $6371/6371.8=0.9998744$ kadardır. Çarpım $0.999574$ olduğundan yolun haritadaki uzunluğu 4997.87 m'dir, yani 2.13 m kısadır. Harita ile arazi, $k=1+h/R=1.0001256$ olan yerde, yani $y^2/2R^2=5.26\times10^{-4}$ ve $y=207$ km için uyuşur.

**3.11** Orta meridyende $\lambda_g=0$ olduğundan $\xi'=\chi$ ve $\eta'=0$ olur; $\sin\chi=\tanh q$ ise konform enlemin tanımıdır. Ekvatorda $\chi=0$, $\xi'=0$ ve $\eta'=\mathrm{arsinh}(\tan\lambda_g)$ olur. O zaman $\sin(\mathrm i\eta')=\mathrm i\sinh\eta'=\mathrm i\tan\lambda_g=\tanh(\mathrm i\lambda_g)$ elde edilir. (İki taraf, $q+\mathrm i\lambda_g$'nin bir doğru üzerinde çakışan türevlenebilir fonksiyonlarıdır, dolayısıyla her yerde çakışırlar.) $\lambda_g=90^\circ$ için tanjant sonsuzdur: küre için bu nokta haritada sonsuz uzağa düşer ve gösterilemez. Projeksiyon bir şerit için yapılmıştır.

## 4. bölüm

**4.1** Ağırlıklar $1/2^2=0.25$ ve $1/0.3^2=11.11$ olur ($\text{cm}^{-2}$ biriminde). Ortalama $(0.25\cdot50.020+11.11\cdot50.005)/11.36=50.0053$ m, standart sapması $1/\sqrt{11.36}=0.297$ cm'dir. Şerit metrenin payı ağırlığın %2.2'sidir. Sonucu 0.3 mm kaydırır ve standart sapmayı 3.00 mm'den 2.97 mm'ye indirir. Asıl yararı denetimdir: lazerin 10 cm'lik kaba bir hatası fark edilirdi.

**4.2** Toplamlar $\sum t=10$, $\sum t^2=30$, $\sum y=35$, $\sum ty=91$ olur. Şu matrislerle

```math
\mathbf N=\begin{pmatrix}5&10\\10&30\end{pmatrix},\qquad \mathbf N^{-1}=\frac1{50}\begin{pmatrix}30&-10\\-10&5\end{pmatrix}
```

offset $(30\cdot35-10\cdot91)/50=2.8$ m, drift $(-10\cdot35+5\cdot91)/50=2.1$ m/min bulunur. Residual'lar $0.2,\ 0.1,\ -1.0,\ 0.9,\ -0.2$ m, toplamları sıfırdır. Redundancy sayıları $1-(30-20t+5t^2)/50$, yani $0.4,\ 0.7,\ 0.8,\ 0.7,\ 0.4$ olur. Bunların toplamı 3'tür.

**4.3** $\mathbf A$ birlerden oluşan bir sütundur, $\mathbf N^{-1}=1/m$ olur ve $\mathbf H$'nin her elemanı $1/m$'dir. Dolayısıyla $r_i=1-1/m$ bulunur. Bulunabilen en küçük hata $4.13 \sigma/\sqrt{1-1/m}$ kadardır: $m=2$ için $5.8\sigma$, $m=5$ için $4.6\sigma$, $m=20$ için $4.2\sigma$. $m=2$ durumunda iki residual hep aynı büyüklükte ve zıt işaretlidir. Hata fark edilir, ama hangi ölçünün hatalı olduğunu kimse söyleyemez.

**4.4** $\hat{\mathbf x}=\mathbf N^{-1}\mathbf A^\top\mathbf W\mathbf y$ ve $\hat{\mathbf v}=(\mathbf I-\mathbf H)\mathbf y$ olduğundan şu yazılır:

```math
\mathrm{Cov}(\hat{\mathbf x},\hat{\mathbf v})=\mathbf N^{-1}\mathbf A^\top\mathbf W\mathbf R(\mathbf I-\mathbf H)^\top .
```

$\mathbf W\mathbf R=\mathbf I$ ise bu, $\mathbf N^{-1}\bigl((\mathbf I-\mathbf H)\mathbf A\bigr)^\top=\mathbf 0$ olur, çünkü $\mathbf H\mathbf A=\mathbf A$'dır. Başka ağırlıklarda $\mathbf W\mathbf R$ çarpımı ortadan kalkmaz; kestirim ile residual'lar genel olarak korelasyonludur. Başka bir deyişle: residual'lar o zaman bilinmeyenler hakkında, kestirimin kullanmadığı bilgiyi hâlâ içerir.

**4.5** (a) $h_1=0$ ile bilinmeyenler $h_2,h_3$ olur; $\mathbf N=\begin{pmatrix}2&-1\cr-1&2\end{pmatrix}$ ve $\mathbf b=(y_1-y_2,\ y_2+y_3)=(-1.001,\ 5.005)$. Buradan $h_2=1.001$ ve $h_3=3.003$ m çıkar. (b) Bu çözümden ortalamasını, yani 1.3347 m'yi çıkarırız: $-1.3347,\ -0.3337,\ 1.6683$ m. Residual'lar iki durumda da $+2,\ +2,\ -2$ mm'dir. Bir ölçünün varyansı birim alınırsa varyanslar şöyledir: (a) $0,\ \frac23,\ \frac23$; (b) her yükseklik için $\frac29$. (b) durumunda varyanslar üç noktanın ortalamasına, (a) durumunda 1. noktaya göredir.

**4.6** Ortalamanın varyansı $\frac1{m^2}\sum_i\sum_jR_{ij}$ olur. İki uçtan da uzaktaki bir değer için satır toplamı $\sigma^2(1+2q+2q^2+\dots)$ kadardır. Geometrik seri $q+q^2+\dots=\frac q{1-q}$ ile bu, $\sigma^2\bigl(1+\frac{2q}{1-q}\bigr)=\sigma^2\frac{1+q}{1-q}$ olur. $m$ satır vardır, bu da (4.26)'yı verir. (Uçlara yakın satırlar daha kısadır; bu ancak seri korelasyon süresinden çok uzun değilse önem taşır.) 60 s ve 1 Hz için $q=e^{-1/60}$ ve çarpan 120'dir. $0.25\cdot120/m=0.0025$ eşitliğinden $m=12\ 000$ s, yani 3 saat 20 dakika çıkar. Bağımsız hatalarda 100 s yeterdi.

**4.7** $\mathbf D=\mathbf A\mathbf Q\mathbf A^\top+\mathbf R$ olsun; o zaman $\mathbf A\mathbf Q\mathbf A^\top=\mathbf D-\mathbf R$ yazılabilir. Buradan:

```math
\begin{aligned}
(\mathbf Q^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A)(\mathbf Q-\mathbf Q\mathbf A^\top\mathbf D^{-1}\mathbf A\mathbf Q)
&=\mathbf I+\mathbf A^\top\bigl[\mathbf R^{-1}-\mathbf D^{-1}-\mathbf R^{-1}(\mathbf D-\mathbf R)\mathbf D^{-1}\bigr]\mathbf A\mathbf Q\\
&=\mathbf I+\mathbf A^\top\bigl[\mathbf R^{-1}-\mathbf D^{-1}-\mathbf R^{-1}+\mathbf D^{-1}\bigr]\mathbf A\mathbf Q=\mathbf I .
\end{aligned}
```

**4.8** Problem neredeyse doğrusal olduğundan $\mathbf L=\mathbf N^{-1}\mathbf A^\top\mathbf W$ matrislerini simüle edilen hatalara uygulamak yeter. Sonuçlardan biri (doğu, kuzey, yukarı, saat; metre):

| | simülasyondaki saçılma | formül |
|---|---|---|
| ağırlıklar $1/\sigma_i^2$ | 0.62, 0.65, 1.66, 1.23 | 0.64, 0.65, 1.66, 1.22, (4.14) ile |
| eşit ağırlıklar | 0.75, 1.10, 2.19, 1.55 | 0.77, 1.10, 2.19, 1.55, (4.13) ile |

İkinci çözümün kovaryansı, bütün ölçülerde $\sigma=1$ m varmış gibi (4.14) ile hesaplansaydı 0.63, 0.60, 1.49 ve 0.85 m bulunurdu; bunlar her bileşen için fazla küçüktür. Bütün pseudorange'lerdeki 3 m'lik ortak hata tümüyle saate geçer (saçılması 3.2 m olur) ve konum bunu fark etmez: ortak bir hata, saat hatasından ayırt edilemez. $3\ \text{m}/\sin E$ biçimindeki bir hata ise yükseklik ile saatin bir bileşimine benzer. Yüksekliği yaklaşık 11 m, yani zenit değerinin üç buçuk katı kadar yanlış yapar; residual'lar iki standart sapmanın altında kalır, dolayısıyla hiçbir test bir şey fark etmez. Troposfer modelindeki bir hata işte böyle etki eder.

## 5. bölüm

**5.1** $K=1/(1+0.25)=0.8$, kestirim $18+0.8\cdot2=19.6$ °C, varyansı $0.8\cdot0.25=0.2$ olur (0.45 °C). Bir saat sonra öngörü 19.6 °C, varyansı $0.2+1=1.2$'dir. $K=1.2/1.45=0.83$, kestirim $19.6+0.83\cdot1.4=20.8$ °C ve varyans $0.83\cdot0.25=0.21$ bulunur.

**5.2** $q\sqrt t$: 5 dakika sonra 1.7 mm, 3 saat sonra 10 mm, 12 saat sonra 21 mm. $q$'nun değeri $10^{-4}\ \mathrm m/\sqrt{\mathrm s}$ olarak kalır, çünkü saniye başına gürültü örnekleme aralığına bağlı değildir. Yalnızca $q^2\Delta t$ içindeki $\Delta t$ değişir.

**5.3** Joseph biçimi açılınca (5.10)'un ilk satırını verir: $\mathbf Q^--\mathbf K\mathbf A\mathbf Q^--\mathbf Q^-\mathbf A^\top\mathbf K^\top+\mathbf K\mathbf D\mathbf K^\top$. $\mathbf K\mathbf D=\mathbf Q^-\mathbf A^\top$ olduğundan son terim $\mathbf Q^-\mathbf A^\top\mathbf K^\top$ olur ve üçüncü terimi götürür. Geriye $(\mathbf I-\mathbf K\mathbf A)\mathbf Q^-$ kalır.

**5.4** cm² biriminde $V(t)=100+(1-100) e^{-2t/600\ \mathrm s}$: 1 min sonra 19, 10 min sonra 87, bir saat sonra 100. Standart sapmalar 4.4, 9.3 ve 10.0 cm'dir. Random walk için $q=10\sqrt{2/600}=0.58\ \mathrm{cm}/\sqrt{\mathrm s}$ ve varyans $1+q^2t$ olur: 4.6, 14 ve 35 cm. Bir dakika sonra ikisi uyuşur, bir saat sonra random walk üç kat kötümserdir.

**5.5** $\boldsymbol\Phi=\mathbf I$ ve $\mathbf S=\mathbf 0$ ile öngörü, filtrelenmiş son durumun kendisidir: $\hat{\mathbf x}_{k+1}^-=\hat{\mathbf x}_k$ ve $\mathbf Q_{k+1}^-=\mathbf Q_k$, dolayısıyla $\mathbf G_k=\mathbf I$. (5.30) bu durumda $\hat{\mathbf x}_k^s=\hat{\mathbf x}_k+\hat{\mathbf x}_{k+1}^s-\hat{\mathbf x}_k=\hat{\mathbf x}_{k+1}^s$ ve $\mathbf Q_k^s=\mathbf Q_{k+1}^s$ verir. Aynı değer ilk epoka kadar geri taşınır. Statik bir konuma smoothing uygulamak her epokta filtrenin son konumunu verir. İşe yaradığı yer yalnızca öteki durumlardır, örneğin troposfer.

**5.6** Hızın $\tau$ anındaki (aralığın başından sayılarak) $dv$ kadar değişmesi aralığın sonuna kadar kalır ve konumu $(\Delta t-\tau) dv$ kadar kaydırır. Aralığın sonundaki duruma katkısı $(\Delta t-\tau,\ 1)^\top dv$ vektörüdür. Değişimler birbirinden bağımsızdır; bu yüzden kovaryanslar toplanır ve toplam bir integrale dönüşür:

```math
\mathbf S=q_a^2\int_0^{\Delta t}\begin{pmatrix}(\Delta t-\tau)^2&\Delta t-\tau\\\Delta t-\tau&1\end{pmatrix}d\tau .
```

İntegraller $\Delta t^3/3$, $\Delta t^2/2$ ve $\Delta t$ eder. Hızın varyansı $\mathrm m^2/\mathrm s^2$ biriminde $q_a^2\Delta t$ olduğundan $q_a$'nın birimi $\mathrm m/\mathrm s^{3/2}$, yani saniyenin karekökü başına bir hızdır.

**5.7** `run_filter`, `L2 = L.copy(); L2[60:] += 0.2` fazıyla çalıştırılır. Koordinatın metre cinsinden hataları, filtre / smoother:

| epok | sıçrama fark edilmemiş | ambiguity yeniden başlatılmış |
|---|---|---|
| 31 | 0.05 / $-0.09$ | 0.05 / $-0.04$ |
| 59 | $-0.03$ / $-0.08$ | $-0.03$ / $-0.03$ |
| 61 | 0.16 / 0.11 | $-0.24$ / 0.06 |
| 81 | 0.16 / 0.12 | 0.14 / 0.07 |
| 120 | 0.12 / 0.12 | 0.07 / 0.07 |

Sıçrama fark edilmezse filtre eski ve yeni ambiguity'nin ortalamasını alır. Sıçramadan sonra koordinat fazla büyüktür ve yavaş yavaş düzelir. Smoother hatayı iki tarafa dağıtır: sıçramadan *önceki*, aslında doğru olan epoklar şimdi $-0.1$ m yanlıştır. Yeni bir ambiguity ile filtre 61. epokta yakınsamaya baştan başlar. Smoother'ın elinde 60'ar epokluk iki ark vardır; her birinin standart sapması 0.046 m yerine $0.5/\sqrt{60}=0.065$ m olur. 1 ile 60 arasındaki epoklar için sonrakilerden hiçbir şey öğrenmez, çünkü sıçramanın öbür tarafına taşınan bir durum yoktur. (Gerçek veride iki parçayı troposfer ve öteki uydular birbirine bağlar.)

**5.8** Tek `update` çağrısının yerine birer satırlık iki çağrı koyun: önce `update(x, Q, y[:1], A[:1], R[:1, :1])`, ardından ikinci satırla aynısı. Hangi sırayla yapılırsa yapılsın durum ve kovaryans yuvarlama hataları ölçüsünde aynı çıkar. Nedeni, (4.35)'te görüldüğü gibi bilginin toplanmasıdır; bir toplam da sıraya bağlı değildir. Bu, $\mathbf R$ köşegen olduğu için olur; korelasyonlu ölçüler önce dönüştürülmelidir (4.8 kısmı). O zaman $\mathbf D$ matrisi tek bir sayıdır ve tersini almak bölmeye dönüşür.

## 6. bölüm

**6.1** $\lambda = 299 792 458/1 176 450 000 = 0.2548$ m. Bir chip'in uzunluğu $299 792 458/10 230 000 = 29.31$ m'dir. Bir chip $1176.45/10.23 = 115$ çevrim içerir; bu tam bir sayıdır, çünkü iki hız da aynı saatten türetilir.

**6.2** (a) $10^{3.8} = 6310$ Hz. (b) Oran yaklaşık $(C/N_0)\cdot T$ kadardır: 1 ms için 6.3 (8 dB), 20 ms için 126 (21 dB). Sinyali güvenle bulmak için bir milisaniye yetmez, 20 ms yeter. (c) $\sigma_\phi = \sqrt{15/6310}/2\pi = 0.0078$ çevrim, 190.3 mm ile çarpınca 1.5 mm. Sinyal metindekinden 7 dB, yani güçte 5 kat zayıftır; bu yüzden gürültü $\sqrt5$ kat büyüktür.

**6.3** Pseudorange 24 592 558.781 m, LLI 0, sinyal gücü basamağı 6'dır. Faz 129 234 731.178 çevrimdir (arkasındaki 06 basamakları yine LLI ve sinyal gücüdür), metre olarak $129 234 731.178\cdot0.190293673 = 24 592 551.65$ m eder.

**6.4** (a) $54 689.977\cdot0.190293673 = 10 407.2$ m. (b) $D = -54 689.977/30 = -1823.0$ Hz. (c) Hayır. Mesafe büyür, uydu uzaklaşır ve Doppler kayması eksidir.

**6.5** Genlik $\sin(x)/x$ çarpanıyla küçülür, burada $x = \pi\delta f T$; güç ise bunun karesiyle küçülür. 1 dB, güçte $10^{-0.1} = 0.794$, genlikte 0.891 çarpanına karşılık gelir. $\sin(x)/x = 0.891$ eşitliği $x = 0.822$, yani $\delta f T = 0.26$ için sağlanır. Demek ki aramada komşu adımların arası $0.52/T$ olabilir: 1 ms için 520 Hz, bu da $-5$ ile $+5$ kHz arasında yaklaşık 20 adım demektir. 20 ms için adımların arası 26 Hz'dir ve yaklaşık 385 adım gerekir. Daha uzun ortalama daha zayıf sinyalleri bulur, ama her adım 20 kat uzun sürer ve adım sayısı 20 kat fazladır.

**6.6** $x_i$ ve $y_i$ chip'ler olsun. Bağımsızlıktan dolayı $\mathrm E[x_iy_i] = \mathrm E[x_i] \mathrm E[y_i] = 0$ olur. Çarpımın varyansı $\mathrm E[x_i^2y_i^2] = 1$'dir. $N$ bağımsız çarpımın ortalamasının varyansı $1/N$, standart sapması $1/\sqrt N$ olur. $N = 1023$ için bu 0.031'dir. C/A kodlarındaki en büyük değer olan $65/1023 = 0.064$ bunun yalnızca iki katıdır. Rastgele kodların 1023 kaydırması arasında $3/\sqrt N$'nin üzerinde değerler beklenirdi. Kodlar böyle büyük değerlerden kaçınacak biçimde kurulmuştur.

**6.7** (Bölümdeki `ca_code` fonksiyonuyla.)

```python
rng = np.random.default_rng(7)
fs = 4.092e6                                              # four samples per chip
time = np.arange(4092) / fs
code = np.repeat(ca_code(5), 4)
y = np.roll(code, 1702) * np.exp(2j * np.pi * 2300 * time)
y = y + 3 * (rng.standard_normal(4092) + 1j * rng.standard_normal(4092)) / np.sqrt(2)
for shift in range(-5000, 5001, 500):
    z = y * np.exp(-2j * np.pi * shift * time)            # remove the assumed Doppler shift
    corr = np.abs(np.fft.ifft(np.fft.fft(z) * np.conj(np.fft.fft(code)))) / 4092
    k = int(np.argmax(corr))
    print(f"{shift:6d} Hz: largest correlation {corr[k]:.2f} at {k / 4:.2f} chips")
```

```text
 -5000 Hz: largest correlation 0.16 at 880.50 chips
 -4500 Hz: largest correlation 0.14 at 275.50 chips
 -4000 Hz: largest correlation 0.14 at 324.75 chips
 -3500 Hz: largest correlation 0.17 at 700.50 chips
 -3000 Hz: largest correlation 0.16 at 447.50 chips
 -2500 Hz: largest correlation 0.16 at 668.75 chips
 -2000 Hz: largest correlation 0.16 at 25.50 chips
 -1500 Hz: largest correlation 0.15 at 488.25 chips
 -1000 Hz: largest correlation 0.16 at 20.50 chips
  -500 Hz: largest correlation 0.15 at 8.50 chips
     0 Hz: largest correlation 0.15 at 732.50 chips
   500 Hz: largest correlation 0.17 at 331.50 chips
  1000 Hz: largest correlation 0.20 at 425.50 chips
  1500 Hz: largest correlation 0.24 at 425.50 chips
  2000 Hz: largest correlation 0.87 at 425.50 chips
  2500 Hz: largest correlation 0.94 at 425.50 chips
  3000 Hz: largest correlation 0.37 at 425.50 chips
  3500 Hz: largest correlation 0.17 at 425.50 chips
  4000 Hz: largest correlation 0.15 at 900.50 chips
  4500 Hz: largest correlation 0.16 at 774.75 chips
  5000 Hz: largest correlation 0.17 at 367.50 chips
```

Korelasyon 2500 Hz'de 0.94, 2000 Hz'de 0.87, 3000 Hz'de 0.37 ve 1500 Hz'de 0.24'tür; hepsi 425.5 chip'lik doğru gecikmededir. Öteki frekanslarda en büyük değerler 0.14 ile 0.20 arasında ve çoğu gelişigüzel gecikmelerdedir: gürültü. (6.10) formülü 200 Hz'lik hata için 0.94, 300 Hz'lik hata için 0.86 öngörür. Böyle bir aramadan sonra tracking loop'lar frekansı ve gecikmeyi tam değerlerine çeker.

**6.8** İkisinde aynı olanlar: uydunun yörüngesi ve saati, iyonosfer, troposfer, multipath, antendeki her şey. Farklı olanlar: alıcıların gürültüsü, saatleri ve bias'ları. Bir uydunun iki pseudorange'inin farkı, bütün uydular için aynı olan saat ve bias farkını ve iki alıcının gürültüsünü içerir. Bir referans uydunun farkını da çıkarırsak geriye yalnızca gürültü kalır. Bu değerde dört ölçü bulunduğundan standart sapması tek bir ölçününkinin iki katıdır (iki alıcı eşit derecede iyiyse).

## 7. bölüm

**7.1** $T_{\text{rev}} = 2\pi\sqrt{(2.96\times10^7)^3/3.986\times10^{14}} = 50 681$ s, yani 14 h 4.7 min. Ortalama hareket saatte $360^\circ/14.078 \text{h} = 25.57^\circ$, hız $\sqrt{GM/a} = 3670$ m/s'dir. 17 dolanım $17\cdot50 681/86 400 = 9.972$ gün sürer; bu 10 yıldız günüdür (9.973 gün).

**7.2** Radyan olarak $M = 1.570796$. $\mathcal E_{k+1} = M+0.02\sin\mathcal E_k$ iterasyonu 1.590796, 1.590792, 1.590792 verir. Demek ki $\mathcal E = 1.590792$ rad $= 91.146^\circ$. (7.11) ile $\nu = \mathrm{atan2}(0.99980\cdot0.99980, -0.01999-0.02) = 92.291^\circ$ ve $r = 26 560\cdot(1+0.02\cdot0.01999) = 26 570.6$ km bulunur. Üç anomali birinden ötekine geçerken yaklaşık $e$ (radyan) kadar değişir.

**7.3** Birinci kısım, $\sin^2\mathcal E = 1-\cos^2\mathcal E$ ile:

```math
\begin{aligned}
x^2+y^2 &= a^2\big[(\cos\mathcal E-e)^2+(1-e^2)(1-\cos^2\mathcal E)\big] \\
&= a^2\big[1-2e\cos\mathcal E+e^2\cos^2\mathcal E\big] = a^2(1-e\cos\mathcal E)^2 .
\end{aligned}
```

İkinci kısım:

```math
\begin{aligned}
x\dot x+y\dot y &= \frac{na^2}{1-e\cos\mathcal E}\big[-(\cos\mathcal E-e)\sin\mathcal E+(1-e^2)\sin\mathcal E\cos\mathcal E\big] \\
&= \frac{na^2}{1-e\cos\mathcal E}\,e\sin\mathcal E\,(1-e\cos\mathcal E) = na^2e\sin\mathcal E .
\end{aligned}
```

**7.4** Bağıl fark $\delta GM/GM = -1.46\times10^{-7}$, dolayısıyla $\delta n/n = -7.3\times10^{-8}$ olur. Uydu 7200 s içinde $7200\cdot3884$ m $= 2.8\times10^7$ m yol alır ve $2.8\times10^7\cdot7.3\times10^{-8} = 2.0$ m geride kalır. Bölümdeki `broadcast` fonksiyonuyla yapılan hesap bunu doğrular: fark yörünge boyunca, hareket yönünün tersine 2.04 m'dir; radyal fark 1 cm'dir. ($a$ değişmez, çünkü $\sqrt a$ mesajın bir parametresidir.)

**7.5** Ufuktaki uydu alıcıdan $\sqrt{26 560^2-6378^2} = 25 783$ km uzakta, alıcının düşeyine dik doğrultudadır. Alıcı $(R,0,0)$ noktasında olsun: uydu doğudaysa $(R, d, 0)$, batıdaysa $(R,-d,0)$, kuzeydeyse $(R,0,d)$ noktasındadır. (7.39) formülü doğuda $-\frac{\omega_e}{c}Rd = -40.0$ m, batıda $+40.0$ m, kuzeyde 0 verir: alıcının hareketi bu son yöne diktir.

**7.6** Açısal momentum $h = r^2\dot\nu$'dür. $h = na^2\sqrt{1-e^2}\approx na^2$ ve $r = a(1-e^2)/(1+e\cos\nu)\approx a(1-e\cos\nu)$ ile şu elde edilir:

```math
\dot\nu = \frac{h}{r^2}\approx n\,(1+2e\cos\nu)\approx n\,(1+2e\cos M) ,
```

Son adımda $\nu$ yerine $M$ yazılabilir, çünkü aralarındaki fark yalnızca $e$'li bir terimdir ve burada $e^2$ verirdi. Zamana göre integral, $dM = n dt$ ile $\nu = M+2e\sin M$ olur. Sabit sıfırdır, çünkü iki açı da yerberide sıfırdır.

**7.7** $m=1$ için $(t-t_0)(t-t_1)$ çarpımı mutlak değerce en büyük değerine, $\Delta^2/4$'e, ortada ulaşır. İkinci türev ivmedir: 0.565 m/s². Demek ki hata en çok $\tfrac12\cdot0.565\cdot\Delta^2/4 = 0.565 \Delta^2/8$ olur. $\Delta$ = 30 s için bu 64 m eder. 1 mm için dayanak noktalarının arasının $\sqrt{8\cdot0.001/0.565} = 0.12$ s olması gerekirdi.

**7.8** (Bölümdeki değişkenlerle.)

```python
for hours in np.arange(0, 3.5, 0.5):
    when = np.datetime64("2024-04-09T00:00") + np.timedelta64(int(hours * 3600), "s")
    r, _, v = precise.state(["G05"], when, velocity=True)
    r, v = r[0], v[0] + np.cross([0, 0, OMEGA_E], r[0])
    h = np.cross(r, v)
    e_vec = np.cross(v, h) / GM - r / np.linalg.norm(r)
    axis = 1 / (2 / np.linalg.norm(r) - v @ v / GM)
    print(when, axis / 1000, np.linalg.norm(e_vec), np.degrees(np.arccos(h[2] / np.linalg.norm(h))))
```

```text
2024-04-09T00:00:00 26557.87165769847 0.005689058637830606 55.61510109069594
2024-04-09T00:30:00 26557.610497039324 0.005683211422561106 55.61487831220972
2024-04-09T01:00:00 26557.861222981577 0.005701456763693367 55.61501124619539
2024-04-09T01:30:00 26558.553826877072 0.0057327767187468105 55.61547806914927
2024-04-09T02:00:00 26559.496241170702 0.0057594109800047436 55.61616573417151
2024-04-09T02:30:00 26560.431276498948 0.005767556657755879 55.61690303389745
2024-04-09T03:00:00 26561.108714449834 0.005755090838227568 55.617509274513466
```

| zaman | $a$ [km] | $e$ | $i$ |
|---|---|---|---|
| 00:00 | 26 557.872 | 0.005689 | 55.6151° |
| 01:00 | 26 557.861 | 0.005701 | 55.6150° |
| 02:00 | 26 559.496 | 0.005759 | 55.6162° |
| 03:00 | 26 561.109 | 0.005755 | 55.6175° |
| yayın | 26 559.473 | 0.005745 | 55.6148° |

Bunlar *oskülatör* elemanlardır: bütün pertürbasyonlar o anda dursaydı uydunun izleyeceği elipsin elemanları. Dünya'nın basıklığı, Ay ve Güneş bunları sürekli değiştirir; $a$ birkaç kilometre oynar. Yayın elemanları ortalama bir elipsi tanımlar, değişimler harmonik düzeltmelerin içindedir. Bu yüzden, ikisi de doğru konumu verdiği halde, iki takım eleman ancak kabaca uyuşur.

## 8. bölüm

**8.1** $dt_r = -2$ µs, $dt^s = +100$ µs. Saatlerin katkısı $c (dt_r-dt^s) = -299 792 458\cdot102\times10^{-6} = -30 578.83$ m olur. Buradan $P_1 = 22 000 000-30 578.83+5+8 = 21 969 434.17$ m çıkar. L2'de iyonosfer gecikmesi $\mu_2I = 1.6469\cdot8 = 13.18$ m olduğundan $P_2 = 21 969 439.34$ m'dir. Faz için $L_1 = 22 000 000-30 578.83+5-8 = 21 969 418.17$ m bulunur.

**8.2** Ionosphere-free: $\delta T$ kadarlık bir değişim iki koda da girer, dolayısıyla kombinasyon $(\alpha_1+\alpha_2) \delta T = \delta T$ kadar değişir. Geometry-free: alıcının hareketi $\rho$'yu iki ölçüde de aynı miktarda değiştirir ve $P_2-P_1$ farkı bunu görmez. Aynı şey saatler için de geçerlidir.

**8.3** $P_2-P_1 = 4.238$ m. $P_{IF} = P_1+\alpha_2(P_2-P_1) = 20 917 789.750-1.5457\cdot4.238 = 20 917 783.199$ m ve $I = 4.238/0.6469 = 6.55$ m. Bias'larla $P_1$ 1.594 m, $P_2$ 2.545 m büyür. Fark 5.189 m, $I$ = 8.02 m olur; bu 1.5 m'lik, yani %22'lik bir değişimdir. $P_{IF}$ ise yalnızca $2.546\cdot1.594-1.546\cdot2.545 = +0.12$ m değişir. Saatin dayandığı `C1W`, `C2W` çiftinde hiç değişmezdi; 12 cm, `C1C` ile `C1W` arasındaki farktan gelir. $I$ değerlerinin ikisi de henüz gerçek iyonosfer değildir: ikisinde de alıcının kod bias'ları vardır, bu alıcı için yaklaşık 5 m (8.8 kısmı).

**8.4** $f_1$ = 1207.14 ve $f_2$ = 1176.45 MHz ile: $a_1 = 1207.14/30.69 = 39.33$, $a_2 = -38.33$, gürültü çarpanı 54.9, $\lambda = c/30.69 \text{MHz} = 9.77$ m. 3 mm'lik faz gürültüsü 16 cm olur. Konum için bu, fazların her birinden tek başına daha kötüdür. Ama dalga boyuna göre 0.017 çevrim eder; mesafe birkaç metreye kadar biliniyorsa tam sayı hemen bulunur. Bilinen bu tam sayı ardından daha kısa dalga boylarının tam sayılarını adım adım bulmaya yardım eder.

**8.5** Wide-lane, $i=1$, $j=-1$:

```math
q = -\frac{f_1}{f_2}\cdot\frac{f_2-f_1}{f_1-f_2} = +\frac{f_1}{f_2} , \qquad\text{narrow lane, } i=j=1:\quad q = -\frac{f_1}{f_2}\cdot\frac{f_2+f_1}{f_1+f_2} = -\frac{f_1}{f_2} .
```

Bunlar fazlar için çarpanlardır. Kodların narrow-lane kombinasyonunda iyonosferin işareti terstir: $+f_1/f_2$. (8.26) farkında çarpanlar $f_1/f_2-f_1/f_2 = 0$ verir.

**8.6** $L_{GF}$, $9\lambda_1-7\lambda_2 = 1.7126-1.7095 = 0.0032$ m değişir; bu yaklaşık olarak kombinasyonun gürültüsü kadardır ve pratikte görülmez. $N_{WL} = N_1-N_2$ ise 2 çevrim, yani $L_{MW}$ içinde 1.72 m değişir; bunu görmek kolaydır. Bunun tersi, iki frekansta eşit slip'lerdir: wide-lane değişmez, ama $L_{GF}$ çevrim başına $\lambda_1-\lambda_2 = -5.4$ cm değişir. Demek ki iki teste de gerek vardır.

**8.7**

```python
rng = np.random.default_rng(1)
n = 7
az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(15, 85, n))
u = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)
A = np.column_stack([-u, np.ones(n)])
y = A @ np.array([3.0, -2.0, 1.0, 50.0]) + 0.01 * rng.standard_normal(n)      # single differences, independent
x_single = np.linalg.lstsq(A, y, rcond=None)[0][:3]
for ref in (0, 3):
    others = [i for i in range(n) if i != ref]
    D = np.eye(n)[others] - np.eye(n)[ref]
    B, z = D @ A[:, :3], D @ y
    W = np.linalg.inv(D @ D.T)
    x_right = np.linalg.solve(B.T @ W @ B, B.T @ W @ z)
    x_equal = np.linalg.lstsq(B, z, rcond=None)[0]
    print(f"reference {ref}: right weights {1000 * np.linalg.norm(x_right - x_single):.6f} mm, equal weights {1000 * np.linalg.norm(x_equal - x_single):.2f} mm")
```

```text
reference 0: right weights 0.000000 mm, equal weights 5.30 mm
reference 3: right weights 0.000000 mm, equal weights 6.10 mm
```

(8.36) matrisiyle, tekli farklardan bulunan çözüme olan fark her referans uydu için sıfırdır ($10^{-9}$ mm'nin altında). Eşit ağırlıklarla fark, referans birinci uyduysa 5.3 mm, dördüncü uyduysa 6.1 mm'dir: sonuç keyfi bir seçime bağlı kalır.

Eşitliğin nedeni: saati en küçük karelerle kestirmek, ölçüleri birlerden oluşan vektöre dik uzaya izdüşürmekle aynı şeydir. $\mathbf D^\top(\mathbf D\mathbf D^\top)^{-1}\mathbf D$ matrisi tam olarak bu izdüşümdür, çünkü $\mathbf D$'nin satırları, referans uydu hangisi olursa olsun, elemanlarının toplamı sıfır olan bütün vektörlerin uzayını gerer.

**8.8** (Bölümdeki değişkenlerle.)

```python
P1, P2, L1, L2, S1 = (obs.grid("G", k) for k in ("C1C", "C2W", "L1C", "L2W", "S1C"))
L1, L2 = L1 * lam1, L2 * lam2
errors = {}
for name, P, m in (("MP1", P1, 1.0), ("MP2", P2, mu2)):
    mp = P - L1 - (m + 1) / (mu2 - 1) * (L1 - L2)
    for s in range(mp.shape[1]):              # remove the mean of every arc; a new arc begins at a gap or a jump
        good = np.nonzero(np.isfinite(mp[:, s]))[0]
        cuts = np.nonzero((np.diff(good) > 5) | (np.abs(np.diff((L1 - L2)[good, s])) > 0.15) | (np.abs(np.diff(mp[good, s])) > 6))[0] + 1
        for arc in np.split(good, cuts):
            mp[arc, s] = mp[arc, s] - mp[arc, s].mean() if arc.size > 40 else np.nan
    errors[name] = mp
for lo in (30, 35, 40, 45, 50):
    m = (S1 >= lo) & (S1 < lo + 5) & np.isfinite(errors["MP1"] + errors["MP2"])
    print(lo, m.sum(), errors["MP1"][m].std(), errors["MP2"][m].std())
```

```text
30 108 0.5870463215643734 0.5727649288564425
35 734 0.4170309031914806 0.5497405209276842
40 701 0.2635952158891515 0.31786675295437705
45 1298 0.14140466938080218 0.17553601139850267
50 661 0.13028757931831864 0.11864869446850787
```

| `S1C` [dB-Hz] | sayı | $MP_1$ [m] | $MP_2$ [m] |
|---|---|---|---|
| 30 - 35 | 108 | 0.59 | 0.57 |
| 35 - 40 | 734 | 0.42 | 0.55 |
| 40 - 45 | 701 | 0.26 | 0.32 |
| 45 - 50 | 1298 | 0.14 | 0.18 |
| 50 - 55 | 661 | 0.13 | 0.12 |

Alçak uydulardan gelen zayıf sinyallerin kod hataları, güçlü sinyallerinkinden dört beş kat büyüktür. Yükseklik açısına ya da C/N0'a bağlı ağırlıkların nedeni budur (13. bölüm). Her arkın ortalaması çıkarılmıştır; dolayısıyla multipath'in sabit kısmı bu sayılarda yoktur.

## 9. bölüm

**9.1** (9.11)'in paydası $1-0.00266\cos94^\circ-0.28\times10^{-6}\times560=1+0.000186-0.000157=1.00003$ olur. Buradan $\text{ZHD}=0.0022768\times948.3/1.00003=2.1590$ m bulunur. 2 hPa'lık bir hata bunu $2\times2.277$ mm = 4.6 mm değiştirir.

**9.2** Üstel fonksiyonun integrali, başlangıç değeri çarpı ölçek yüksekliğidir: $10^{-6}\times273\times8400\ \text{m}=2.293$ m. $h$ yüksekliğinin üstündeki pay $e^{-h/H}=e^{-20/8.4}=0.092$, yani %9 ya da 21 cm'dir.

**9.3** Hidrostatik gecikme: (9.11)'i $H=900$ m için tersine çeviririz. $\cos2\varphi=\cos92^\circ=-0.0349$ ile payda 0.99984 ve $p(H)=2.080\times0.99984/0.0022768=913.4$ hPa olur. (9.33) ile 600 m yukarı çıkmak basıncı $(1-2.26\times10^{-5}\times600)^{5.225}=0.93115$ ile çarpar, dolayısıyla $p(h)=850.5$ hPa. 1500 m'de payda 0.99967'dir ve $\text{ZHD}=0.0022768\times850.5/0.99967=1.937$ m çıkar. Islak gecikme: $0.120 e^{-600/2000}=0.0889$ m.

**9.4** Gaz yasasından ve hidrostatik denklemden, (9.12)'deki gibi, $\kappa=R_d\beta/g_m$ olmak üzere $T/T_0=(P/P_0)^\kappa$ elde edilir. $\pi=P/P_0$ ve $dh/T=-\frac{R_d}{g_m}\frac{d\pi}{\pi}$ ile:

```math
\int\frac{e}{T}dh = \frac{R_de_0}{g_m}\int_0^1\pi^{\lambda}d\pi = \frac{R_de_0}{g_m(\lambda+1)},\qquad
\int\frac{e}{T^2}dh = \frac{R_de_0}{g_mT_0}\int_0^1\pi^{\lambda-\kappa}d\pi = \frac{R_de_0}{g_mT_0(\lambda+1-\kappa)} .
```

İkinci integralin birinciye oranı $1/T_m=\frac{1}{T_0}\frac{\lambda+1}{\lambda+1-\kappa}$ olur. $\kappa=287.05\times0.0065/9.784=0.1907$ ve $\lambda=3$ için: $T_m=288.15\times3.8093/4=274.4$ K. Örnek 274.5 K verir; küçük fark, 11 km'nin üstündeki sabit sıcaklıklı katmandan ve yerçekiminin yükseklikle değişmesinden gelir.

Üs için $T_m$'yi, $k_2'$ olmadan, (9.19)'a koyarız: $\text{ZWD}=10^{-6}\frac{k_3R_d}{g_m(\lambda+1-\kappa)}\frac{e_0}{T_0}$. $\lambda+1-\kappa=\frac{0.3776\times287.05/9.784}{2.8576}=3.877$ ise bu, $0.002277\times1255 e_0/T_0$ ifadesine eşittir; demek ki $\lambda=3.07$.

**9.5** $\cos^2E\approx1$ alınırsa (9.24), $h$ yüksekliğindeki tek bir katman için $1/\sqrt{\sin^2E+2h/R}$ olur. 0.002001 sabiti $2h/R$'dir ve $h=0.002001\times6371/2=6.4$ km verir. 1.001 çarpanı fonksiyonu zenitte 1 yapar, çünkü $\sqrt{1.002001}=1.001$. Bütün atmosferin yerini etkin bir yükseklikteki tek bir katman alır.

| $E$ | $1/\sin E$ | basit fonksiyon | ışın izleme, hidrostatik | ışın izleme, ıslak |
|---|---|---|---|---|
| 5° | 11.474 | 10.218 | 10.133 | 10.755 |
| 10° | 5.759 | 5.582 | 5.553 | 5.658 |

Işın izleme değerleri örnektekiler arasında enterpole edilmiştir. Hidrostatik gecikmenin hatası 5°'de 0.085 × 2.3 m = 20 cm, 10°'de 7 cm'dir. Yükseklik açısı sınırı 10° olan SPP için bu yeterlidir.

**9.6** Modellenen gecikme sonunda 4 cm eksik kalır. 9.11 kısmındaki tabloya göre yükseklik, hatanın yaklaşık üç katı kadar fazla çıkar: anten yerinde durduğu halde seri üç saatte yaklaşık 12 cm yükselir. Saat de benzer bir miktarı üstlenir. Residual'lar, alçak yükseklik açılarındaki birkaç milimetre dışında, neredeyse hiçbir şey göstermez.

**9.7** (a) $e^{-u^2}$'nin türevi $-2u e^{-u^2}$'dir. $u=(u-t)+t$ yazarak şunu elde ederiz:

```math
2n\,I_n+2t\,I_{n-1} = 2\int_t^\infty\left[\frac{(u-t)^n}{(n-1)!}+t\,\frac{(u-t)^{n-1}}{(n-1)!}\right]e^{-u^2}du
= \int_t^\infty\frac{(u-t)^{n-1}}{(n-1)!}\,2u\,e^{-u^2}du .
```

$2u e^{-u^2}=-\frac{d}{du}e^{-u^2}$ ile kısmi integrasyon, $n\ge2$ için sınır terimi bırakmaz ve $\int_t^\infty\frac{(u-t)^{n-2}}{(n-2)!}e^{-u^2}du=I_{n-2}$ verir. $n=1$ için integral $\int_t^\infty2u e^{-u^2}du=e^{-t^2}=I_{-1}$ olur. Demek ki $2nI_n+2tI_{n-1}=I_{n-2}$.

(b) $q_n=I_n/I_{n-1}$ olsun. İndirgeme bağıntısını $I_{n-1}$'e bölünce $1/q_{n-1}=2t+2n q_n$, yani $q_{n-1}=\dfrac{1}{2t+2n q_n}$ çıkar. Başlangıç $q_0=I_0/I_{-1}=e^{t^2}\int_t^\infty e^{-u^2}du=\frac{\sqrt\pi}{2}e^{t^2}\mathrm{erfc}(t)$ değeridir. Buradan:

```math
\sqrt\pi\,e^{t^2}\mathrm{erfc}(t) = 2q_0 = \frac{1}{t+q_1},\qquad
n\,q_n = \frac{n}{2t+2(n+1)\,q_{n+1}} = \frac{n/2}{t+(n+1)\,q_{n+1}} .
```

İkinci bağıntıyı $n=1,2,3,\dots$ için art arda yerine koyunca şu çıkar: $\dfrac{1}{t+} \dfrac{1/2}{t+} \dfrac{1}{t+} \dfrac{3/2}{t+}\cdots$

**9.8** `A` matrisine $m_g\cos\alpha$ ve $m_g\sin\alpha$ sütunlarını ekleyin, hata olarak $0.5 m_g\cos\alpha$ (mm) kullanın. Düzgün dağılmış 400 uyduyla, gradyan kestirilmediğinde şu bulunur:

| yükseklik açısı sınırı | kuzey hatası [mm] | yükseklik hatası [mm] |
|---|---|---|
| 5° | −2.1 | −0.2 |
| 10° | −1.8 | −0.1 |
| 20° | −1.4 | −0.1 |

Gradyanlar kestirilirse iki hata da sıfırdır, çünkü model eksiksizdir. Yatay konum gradyanın yaklaşık dört katı kadar kayar (burada güneye, yani gecikmelerin uzun olduğu taraftan uzağa). Yükseklik neredeyse değişmez, çünkü gökyüzünün karşılıklı taraflarında etki birbirini götürür.

## 10. bölüm

**10.1** $\frac12(1-z-e^{-z}/\cos\chi)$ üssünün türevi $\frac12(-1+e^{-z}/\cos\chi)$'dir; bu, $e^{-z}=\cos\chi$, yani $z=\ln(1/\cos\chi)$ için sıfır olur. Bu noktada $e^{-z}/\cos\chi=1$ ve yoğunluk $N_0\exp\frac12(-z)=N_0\sqrt{\cos\chi}$'dir. $\chi=70^\circ$ için: $z=1.07$ ($H=60$ km ile maksimum 64 km daha yukarıdadır), $N=0.585 N_0$.

**10.2** (10.10)'a göre $I=(P_2-P_1)/(\mu_2-1)=6.8/0.64694=10.51$ m. Elektron içeriği $\text{STEC}=I f_1^2/\kappa=10.51/0.1624=64.7$ TECU'dur. Ionosphere-free uzaklık $P_1-I=22\ 345\ 668.39$ m çıkar.

**10.3** $a=f_p^2$ ile $n^2=1-a/f^2$ yazılır. $f$'ye göre türev $2n \frac{dn}{df}=\frac{2a}{f^3}$, dolayısıyla $n f\frac{dn}{df}=\frac{a}{f^2}$ olur. O zaman $n n_g=n^2+n f\frac{dn}{df}=1-\frac a{f^2}+\frac a{f^2}=1$. Demek ki faz hızı ile grup hızı $v_\varphi v_g=c^2$ bağıntısını tam olarak sağlar. Gecikme ile ilerlemenin eşit büyüklükte olması ise yalnızca birinci mertebede doğrudur: $n_g=1/n$.

**10.4** $\sqrt{1-X}=1-\frac X2-\frac{X^2}8-\dots$, burada $X=2\kappa N_e/f^2$. Üçüncü terim $-\frac{\kappa^2N_e^2}{2f^4}$ olur; integrali faz etkisidir. Grup için (10.6), $-b f^{-4}$ terimini $-bf^{-4}+4bf^{-4}=+3bf^{-4}$ yapar; koda etkisi $+\frac{3\kappa^2}{2f^4}\int N_e^2ds$ olur. Sayılar: $\int N_e^2ds\approx0.66\times3\times10^{12}\times2\times10^{18}=3.96\times10^{30}\ \text m^{-5}$, $\kappa^2/2=812.4$, $f_1^4=6.16\times10^{36}$. Faz 0.52 mm ileri gelir, kod 1.6 mm gecikir.

**10.5** Koşullar $\sum a_j=1$ (geometri), $\sum a_j/f_j^2=0$ ve $\sum a_j/f_j^3=0$ biçimindedir.

```python
import numpy as np
f = np.array([1575.42, 1227.60, 1176.45]) / 1575.42
a = np.linalg.solve([np.ones(3), f**-2, f**-3], [1, 0, 0])
print(np.round(a, 2), round(np.sqrt(a @ a), 1))      # [  7.08 -26.13  20.05] 33.7
```

```text
[  7.08 -26.13  20.05] 33.7
```

Gürültü 3 yerine 34 ile çarpılır. Birkaç milimetrelik bir etkiyi gidermek uğruna 2 mm'lik faz gürültüsü 7 cm olur. Kombinasyon işe yaramaz; bir harita ve bir manyetik alan modeliyle düzeltmek çok daha iyidir.

**10.6** $F=2$ demek $\cos z'=\frac12$, $z'=60^\circ$ demektir. (10.18)'e göre $\cos E=\sin z=\frac{6821}{6371}\sin60^\circ=0.9272$, dolayısıyla $E=22.0^\circ$, $z=68.0^\circ$ ve $\psi=z-z'=8.0^\circ$ olur. Güneyde ($\alpha=180^\circ$) boylam aynı kalır ve (10.20) $\sin\varphi_p=\sin(\varphi-\psi)$ verir: pierce point 39.0° N, 8° E noktasında, alıcının 890 km güneyinde, Sardinya kıyısındadır.

**10.7** Hesabı zamanın bir fonksiyonu haline getirin ve bunu $E=15^\circ$, $\alpha=180^\circ$ ile her çeyrek saat için çağırın. Eğiklik çarpanı $1+16 (0.53-0.0833)^3=2.43$ olur. Gece değeri $2.43\times1.5$ m = 3.6 m, maksimum saat 14 h'te 19.5 m'dir. Gecikme, yerel saatle yaklaşık 5.6 h ile 22.4 h arasında gece değerinden farklıdır (33 ile 34 saat arasındaki bir periyotla $\lvert x\rvert<1.57$ koşulu): 2024'ün bu modelinde "gündüz" 17 saat sürer, çünkü katsayılar akşamki yavaş azalmayı yansıtmaya çalışır.

**10.8** Örneğin:

```python
import numpy as np
rng = np.random.default_rng(1)
minutes = np.arange(121) * 0.5
stec = 40 + 0.1 * minutes - 0.002 * minutes**2
stec[60:] += np.cumsum(rng.normal(0, 0.3, 61))
def roti(s):
    rot = np.diff(s) / 0.5
    return np.round([rot[i:i + 10].std() for i in range(0, 120, 10)], 2)
slip = stec.copy()
slip[25:] += (0.19029 - 0.24421) / 0.10504            # one cycle on both frequencies
print(roti(stec)); print(roti(slip))
```

```text
[0.01 0.01 0.01 0.01 0.01 0.06 0.38 0.27 0.81 0.62 0.32 0.45]
[0.01 0.01 0.31 0.01 0.01 0.06 0.38 0.27 0.81 0.62 0.32 0.45]
```

Sakin yarıda ROTI 0.01, bozuk yarıda 0.3 ile 0.8 TECU/dk arasındadır; yarım dakikada 0.3 TECU adım atan bir random walk için beklenen değer 0.6'dır. İki frekansta birer çevrimlik slip $L_1-L_2$'yi $\lambda_1-\lambda_2=-5.4$ cm değiştirir; bu 0.51 TECU, yani tek bir ROT değerinde 1.03 TECU/dk eder. Bu pencerenin ROTI değeri 0.01'den 0.31'e çıkar. Tek başına bir slip, bozulmuş bir iyonosfer gibi görünür.

## 11. bölüm

**11.1** Ofsetler, metre cinsinden ölçüler gibi birleştirilir. Ionosphere-free için 2.5457 ve $-1.5457$ çarpanlarıyla: kuzey $2.5457\times0.6-1.5457\times0.2=1.22$ mm, doğu 1.72 mm, yukarı $2.5457\times90.4-1.5457\times118.0=47.7$ mm. Wide-lane için $f_1/(f_1-f_2)=4.5294$ ve $-f_2/(f_1-f_2)=-3.5294$ ile: 2.0, 2.5 ve $-7.0$ mm. Bir kombinasyonun "faz merkezi" antenin dışında kalabilir.

**11.2** Düzeltme yapılmazsa her ölçü $-\mathbf a\cdot\mathbf u^s$ hatasını içerir. Gözlem denkleminde koordinatların katsayıları $-\mathbf u^s$'dir ([4. bölüm](04-least-squares.md)). Dolayısıyla $-\mathbf a\cdot\mathbf u^s$ hatası, alıcının $\mathbf a$ kadar kaymasının doğuracağı etkinin tam kendisidir. En küçük kareler çözümü, uydular ve ağırlıklar ne olursa olsun bunu eksiksiz yeniden üretir, $\delta\hat{\mathbf x}=\mathbf a$; residual'lar da hiçbir şey göstermez. Kestirilen konum, ARP'nin değil faz merkezinin konumudur.

**11.3** $E=0$ için $\sin\eta_{\max}=R/r^s$: Galileo $\arcsin(6371/29600)=12.4^\circ$, yer sabit uydu $8.7^\circ$. Alçak yörüngedeki alıcı için formüldeki yarıçap kendi yörüngesininkidir, 7171 km: $15.7^\circ$. (Böyle bir alıcı yerel yatayının altındaki uyduları da görür, $E<0$; ama $\cos E$ en büyük değerini $E=0$'da aldığından nadir açısı daha fazla büyümez.) Demek ki alçak uyduların konumu belirlenecekse uydu antenlerinin değişimleri yaklaşık 16 - 17°'ye kadar bilinmelidir. Yer istasyonları bunları ancak 14°'ye kadar belirler.

**11.4** (11.9)'a göre $\dot\mu=360^\circ/43082\ \text s=0.00836$°/s ile: $\beta=0.5^\circ$ için 0.96°/s, 3° için 0.16°/s, 20° için 0.023°/s. 0.11°/s sınırı $\tan\beta<0.00836/0.11=0.076$, yani $\lvert\beta\rvert<4.3^\circ$ için aşılır.

**11.5** $q_0=\cos\frac\theta2=0.9239$, dolayısıyla $\theta=45^\circ$'dir ve eksen $z$'dir. Matris şudur:

```math
\mathbf M = \begin{pmatrix}0.7071&-0.7071&0\\0.7071&0.7071&0\\0&0&1\end{pmatrix},\qquad \mathbf M\,(1,0,0)^\top=(0.7071,0.7071,0)^\top ,
```

Bu, vektörün $z$ etrafında +45° dönmesidir. Gövde sisteminin eksenleri +45° döndürülürse, bu eksenler sabit sistemde $\mathbf M$'nin sütunlarıdır. *Sabit* bir vektörün dönmüş sistemdeki koordinatları, bu eksenlerle skaler çarpımlarıdır: $\mathbf v_{\text{body}}=\mathbf M^\top\mathbf v$; $(1,0,0)$ vektörü $(0.7071,-0.7071,0)$ olur, yani −45° dönmüştür. Bir ORBEX dosyası bu duruş için vektör kısmı ters işaretli olan $(0.9239,0,0,-0.3827)$ kuaterniyonunu içerirdi, çünkü orada tanım gereği $\mathbf v_{\text{body}}=\mathbf M(\mathbf q)\mathbf v_{\text{ECEF}}$ geçerlidir.

**11.6** $L_1-L_2$, çevrim başına $\lambda_1\omega-\lambda_2\omega=(\lambda_1-\lambda_2) \omega=-5.4$ cm değişir. Melbourne-Wübbena kombinasyonunun faz kısmı $\frac{f_1L_1-f_2L_2}{f_1-f_2}=\frac{c (\phi_1-\phi_2)}{f_1-f_2}$'dir ve iki faz da aynı $\omega$ kadar değişir; kod kısmı değişmez. Demek ki etki sıfırdır ve düzeltme unutulursa wide-lane ambiguity'ye bir şey olmaz. Narrow-lane ambiguity ise $\omega$ çevrim yanlış olur.

**11.7** Bütün büyüklükler uzunluk biriminde ve $b=a\cos\theta$ alınırsa üçgenlerin toplamı $S(x)=1-\frac{\lvert x\rvert}{T_c}+b\left(1-\frac{\lvert x-\delta\rvert}{T_c}\right)$ olur. Early örneği $x=e-\frac d2<0$: $\lvert x\rvert=\frac d2-e$, $\lvert x-\delta\rvert=\delta+\frac d2-e$. Late örneği $x=e+\frac d2<\delta$: $\lvert x\rvert=e+\frac d2$, $\lvert x-\delta\rvert=\delta-e-\frac d2$. İki $S$ değerini eşitleyip $T_c$ ile çarpınca:

```math
-\left(\tfrac d2-e\right)-b\left(\delta+\tfrac d2-e\right) = -\left(e+\tfrac d2\right)-b\left(\delta-e-\tfrac d2\right)
\ \Longrightarrow\ 2e-b d=0\ \Longrightarrow\ e=b\,\frac d2 .
```

Yol farkı $\delta$ denklemden düşmüştür.

**11.8**

```python
import numpy as np
f1, f2, c = 1575.42e6, 1227.60e6, 299792458.0
a1 = f1**2 / (f1**2 - f2**2)
E = np.arange(np.radians(5), np.radians(85), 1.2e-4)            # one value per second
a, delta = 0.3 * np.exp(-np.degrees(E) / 20), 2 * 2.0 * np.sin(E)
def error(f):
    theta = 2 * np.pi * delta * f / c
    return 1000 * c / f / (2 * np.pi) * np.arctan2(a * np.sin(theta), 1 + a * np.cos(theta))
combination = a1 * error(f1) + (1 - a1) * error(f2)
rms = lambda x: np.sqrt(np.mean(x**2))
print("RMS [mm]: L1 %.1f, L2 %.1f, ionosphere-free %.1f (largest %.0f)" % (rms(error(f1)), rms(error(f2)), rms(combination), np.abs(combination).max()))
for minutes in (5, 20, 60):
    n = 60 * minutes
    print(minutes, "min: RMS of the session means %.1f mm" % rms(combination[: combination.size // n * n].reshape(-1, n).mean(axis=1)))
```

```text
RMS [mm]: L1 1.8, L2 2.3, ionosphere-free 6.0 (largest 30)
5 min: RMS of the session means 2.9 mm
20 min: RMS of the session means 0.5 mm
60 min: RMS of the session means 0.4 mm
```

Sonuç L1'de 1.8 mm, L2'de 2.3 mm, kombinasyonda 6.0 mm'dir; tek tek değerler 30 mm'ye kadar çıkar. 5, 20 ve 60 dakikalık ortalamaların RMS değeri 2.9, 0.5 ve 0.4 mm'dir. Periyot 7 ile 12 dakika arasında olduğundan beş dakika pek yardımcı olmaz. 20 dakikadan başlayarak birden fazla periyodun ortalaması alınır. Azalma, beyaz gürültünün $1/\sqrt n$ yasasına uymaz.

## 12. bölüm

**12.1** Gelgit ivmesi $M_b/d^3$ ile orantılıdır. Ay'ın kütlesi 0.0123 Dünya kütlesi, uzaklığı $3.844\times10^8$ m'dir. Oran $\frac{0.815}{0.0123}\left(\frac{3.844\times10^8}{4.1\times10^{10}}\right)^3=5.5\times10^{-5}$ çıkar. Venüs'ün en büyük gelgiti Ay'ınkinin ‰0.05'i, yani yaklaşık bir milimetrenin yüzde biri kadardır. Hiçbir gezegeni hesaba katmak gerekmez.

**12.2** Değişim $(406.7/356.5)^3=1.48$ kattır. Ay yakındayken gelgit, uzakta olduğu zamankinin yaklaşık bir buçuk katıdır.

**12.3** $\epsilon=-2x\cos\zeta+x^2$ ve $x=r/d$ ile:

```math
(1+\epsilon)^{-1/2} = 1-\tfrac12(-2x\cos\zeta+x^2)+\tfrac38\,(4x^2\cos^2\zeta+\dots)+\dots
= 1+x\cos\zeta+x^2\left(\tfrac32\cos^2\zeta-\tfrac12\right)+O(x^3) ,
```

Bunlar (12.3)'ün ilk üç terimidir.

**12.4** $A=\sin\varphi\sin\delta$, $B=\cos\varphi\cos\delta$ olsun. O zaman:

```math
\tfrac32\cos^2\zeta-\tfrac12 = \tfrac32A^2+\tfrac34B^2-\tfrac12\;+\;3AB\cos H\;+\;\tfrac34B^2\cos2H .
```

Son terim (12.11)'deki terimdir. İkincisi $3\sin\varphi\cos\varphi\sin\delta\cos\delta\cos H=\frac34\sin2\varphi\sin2\delta\cos H$ olur. Birincisi için $a=\sin^2\varphi$ ve $b=\sin^2\delta$ ile: $\frac32ab+\frac34(1-a)(1-b)-\frac12=\frac94ab-\frac34a-\frac34b+\frac14=\left(\frac32a-\frac12\right)\left(\frac32b-\frac12\right)$.

**12.5** Ekvatorda $P_2(\sin\varphi)=-\frac12$, dolayısıyla $h_2=0.6081$ olur. Ay, $\zeta=0$: yukarı doğru $0.6081\times0.358=0.218$ m; yatay bileşen yoktur, çünkü $\hat{\mathbf r}_b-\cos\zeta \hat{\mathbf r}=0$. Güneş, $\zeta=90^\circ$: $-\frac12\times0.6081\times0.165=-0.050$ m; yine yatay bileşen yoktur, çünkü $\cos\zeta=0$. İkisi birlikte +16.8 cm eder. Güneş de zenitteyse +31.8 cm. Yatay yer değiştirme $\zeta=45^\circ$'de en büyüktür.

**12.6** $P_2(\sin60^\circ)=0.625$ ve (12.13) $\bar u_r=(-0.1206+0.0001\times0.625)\times0.625=-75.3$ mm verir. Ortalama gelgitli yükseklik 1234.492 m'dir. 45°'de $P_2=0.25$ ve $\bar u_r=-30.1$ mm olur. İki istasyon arasındaki yükseklik farkı, iki sistemde birbirinden 45 mm farklıdır.

**12.7** $\sin2\theta$ çarpanı 45° ve 135° kutup uzaklıklarında (colatitude), yani ±45° enlemlerinde en büyüktür; ekvatorda ve kutuplarda sıfırdır. Oralarda merkezkaç kuvvetindeki değişim yalnızca yataydır. Olabilecek en büyük değer $33\times0.4=13$ mm'dir ve kutbun kaydığı yöndeki boylamda görülür (Dünya'nın öbür tarafında ise ters işaretle).

**12.8** Bölümdeki `solid_tide` fonksiyonunu `days = start + np.arange(0, 30, 1/24)` ile kullanın, düşey bileşeni alın; bir sabitten ve `ARGUMENTS` hızları için $\cos\omega_jt$, $\sin\omega_jt$ sütunlarından bir tasarım matrisi kurun. Genlik $\sqrt{a_j^2+b_j^2}$ olur. 41° N, 29° E için $M_2$ yaklaşık 83 mm, $S_2$ 46 mm, $O_1$ 70 mm ve $K_1$ 78 mm bulunur; modelde olmayan gelgit bileşenlerinden (en başta $N_2$) 20 mm RMS'lik residual'lar kalır. İki salınımı ayırmak için zaman serisi, fazlarının birbirinden yaklaşık bir tam tur uzaklaşmasına yetecek kadar uzun olmalıdır. $K_1$ ve $P_1$ için bu $2\pi/(\omega_{K_1}-\omega_{P_1})=183$ gün sürer. Bir ayda $K_1$ için bulunan genlik ikisinin toplamınındır; $S_2$ de aynı biçimde $K_2$'yi içerir.

## 13. bölüm

**13.1** Bütün pseudorange'ler $c\cdot0.5\ \text{ms}=149.9$ km fazla uzundur. Gönderilme anı 0.5 ms yanlış olur ve uydular gerçek yerlerinden $3900\ \text{m/s}\cdot0.0005\ \text{s}\approx2$ m uzakta, her biri kendi hareketi yönünde kaymış olarak hesaplanır. Böyle bir hata bütün uydular için aynı değildir ve konuma girer.

**13.2** Bütün uydular aynı yükseklik açısındaysa yükseklik sütunu her satırda $-\sin45^\circ$, yani saat sütununun $-0.707$ katıdır. Orantılı iki sütun $\mathbf A^\top\mathbf A$'yı tekil yapar: daha yüksek bir konum, saatin daha geri olmasından ayırt edilemez. Doğu ve kuzey yine de belirlidir.

Beşinci uyduyla $\sin E$'nin ortalaması $(4\cdot0.7071+1)/5=0.7657$, $\sin^2E$'nin ortalaması $(4\cdot0.5+1)/5=0.6$ olur. Buradan $\mathrm{var}(\sin E)=0.6-0.7657^2=0.01373$, $G_{UU}=1/(5\cdot0.01373)=14.6$ ve VDOP $=3.8$ çıkar. Yatay bileşenler için $\sum\cos^2E\sin^2\alpha=2\cdot0.5=1$, dolayısıyla $G_{EE}=G_{NN}=1$ ve HDOP $=\sqrt2=1.41$ olur. (13.18) de aynı sonucu verir: $2/(5\cdot0.4)=1$.

**13.3** Bu tek uydunun satırı $(-\mathbf u^\top,\ 1)$ olsun; 1, uydunun kendi saati $q$'nun sütunundadır ve başka hiçbir satırın bu sütunda elemanı yoktur. $q$'nun normal denklemi $w (-\mathbf u^\top\delta\mathbf r+q)=w y$, dolayısıyla $q=y+\mathbf u^\top\delta\mathbf r$ olur: konum ne olursa olsun, saat bu uydunun residual'ını sıfır yapar. Bunu öteki bilinmeyenlerin normal denklemlerine koyarız. Uydunun konumun normal matrisine katkısı $w \mathbf u\mathbf u^\top$'dir; $q$'nun yok edilmesi ise $(w\mathbf u) w^{-1}(w\mathbf u)^\top=w \mathbf u\mathbf u^\top$ çıkarır. Ne matriste ne de sağ tarafta geriye bir şey kalır.

**13.4** Yatay: $0.9\cdot1.2=1.1$ m; düşey: $1.6\cdot1.2=1.9$ m. (13.18)'e göre $s_0=\sin10^\circ=0.174$ ile HDOP $=\sqrt{2G_{EE}}=\sqrt2\cdot1.828/\sqrt n$ olur. Bunu 0.9'a eşitleyince $n=(1.414\cdot1.828/0.9)^2\approx8.3$ çıkar: sekiz dokuz uydu.

**13.5** Bütün ölçülere eklenen bir $k$ sabiti $\mathbf y$'ye $k \mathbf e$ ekler; $\mathbf e$ birlerden oluşan vektördür. Bu vektör $\mathbf A$'nın son sütunudur: $\mathbf e=\mathbf A (0,0,0,1)^\top$. Dolayısıyla çözüm $(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\mathbf A (0,0,0,k)^\top=(0,0,0,k)^\top$ kadar değişir. Yalnızca saat değişir. Bütün uydular için aynı olan her şey konum için zararsızdır: anten kablosundaki ve alıcıdaki gecikmeler, uydu saatlerinin ortak hatası (ürünün zaman ölçeği) ve atmosfer gecikmesinin bütün uydularda ortak olan kısmı.

**13.6** Ionosphere-free kombinasyonlarda kod ve faz $I$ içermez. Türetmede $\bar P_{k-1}+L_k-L_{k-1}-\rho_k=d_{k-1}$ eşitliğinde $\Delta I$ terimi bulunmaz; dolayısıyla $d_k=(1-1/m) d_{k-1}$ olur ve bu sıfıra gider. Gürültü kalır: $\sigma_{IF}$ 2.98 kat büyüktür ve $m$ epokluk ortalama bunu kararlı durumda yaklaşık $\sqrt{2m-1}$ kat küçültür (her yeni ağırlık $1/m$'dir ve $\sum_i m^{-2}(1-1/m)^{2i}=1/(2m-1)$).

**13.7** Çözümsüz epoklar sonsuz kötü sayılırsa medyanlar yalnız GPS için 9.0, iki saatli iki sistem için 3.8, tek saatli iki sistem için 3.7 olur. İkinci uydu sisteminin kazandırdığı, saatinin götürdüğünden çok daha fazladır. Çözümsüz epokları medyanın dışında bırakan, bölümdeki haliyle `dops` ile yalnız GPS 6.75 verir. (`satellites` fonksiyonu ile `truth` ve `enu` değişkenleri bölümdekilerdir.)

```python
def pdop(groups, mask, clocks):
    rows = []
    for g, sat in enumerate(groups):
        d = (sat - truth) @ enu.T
        u = d / np.linalg.norm(d, axis=1)[:, None]
        u = u[u[:, 2] > np.sin(mask)]
        c = np.zeros((len(u), clocks))
        c[:, min(g, clocks - 1)] = 1
        rows.append(np.hstack([-u, c]))
    A = np.vstack(rows)
    A = A[:, np.abs(A).sum(axis=0) > 0]                 # a system without satellites has no clock
    if A.shape[0] < A.shape[1]:
        return np.inf
    return np.sqrt(np.trace(np.linalg.inv(A.T @ A)[:3, :3]))

r = []
for t in np.arange(0, 86164, 300):
    gps, gal = satellites(t), satellites(t, 3, 8, 29.6e6, np.radians(56))
    r.append([pdop([gps], np.radians(30), 1), pdop([gps, gal], np.radians(30), 2), pdop([gps, gal], np.radians(30), 1)])
print(np.median(r, axis=0))
```

```text
[9.01206504 3.8186603  3.69021557]
```

**13.8** Çarpım terimi $80\cdot700/c=0.19$ mm/s'dir: ihmal edilebilir. İkinci hata $1\ \text{m/s}^2\cdot0.5\ \text{s}=0.5$ m/s, yani gürültüden iki üç büyüklük mertebesi fazladır. Hareketli alıcılarda Doppler kaymasının hangi ana ait olduğunun tanımı, görelilikle ilgili bütün inceliklerden daha önemlidir.

## 14. bölüm

**14.1** Geometry-free, (14.4): $-2\cdot0.1903+0.2442=-0.136$ m. Melbourne-Wübbena: $-2+1=-1$ çevrim. Ionosphere-free: $c (f_1n_1-f_2n_2)/(f_1^2-f_2^2)=-2\cdot0.484+0.377=-0.591$ m.

**14.2** $f_1/f_2=1.3051=77/59$. İyi yaklaşımlar $4/3=1.333$, $9/7=1.286$ ve $13/10=1.300$ kesirleridir. 10 çevrime kadar en küçük atlamayı (4, 3) çifti verir: $4\cdot0.19029-3\cdot0.24835=0.016$ m. Ardından $-26$ mm ile (9, 7), 32 mm ile (8, 6) ve $-42$ mm ile (5, 4) gelir. Melbourne-Wübbena yalnızca bir çevrim değişir ve (4, 3)'ü göstermez. Ionosphere-free faz 0.78 m atlar.

**14.3** $L_{GF}$'nin değişme hızı $0.647\cdot1.5=0.97$ mm/s'dir; değişimler 1 mm, 29 mm ve 0.29 m olur. Test büyüklüğü her durumda sıfırdır, çünkü sabit hız kendini götürür. Gecikmenin ikinci türevi $a$ ise ikinci fark $0.647 a \Delta t^2$'dir: 1 s'de pratikte hiçbir şey, 30 s'de 0.6 mm, 300 s'de 58 mm. 5 dakikalık aralıkta iyonosferin bu olağan davranışı bile (1, 1) slip'i kadar büyüktür.

**14.4** $P_3=\tilde\rho+\mu_3I+M_3$. $P_3+aL_1+bL_2$ için koşullar $1+a+b=0$ ve $\mu_3-a-\mu_2b=0$ biçimindedir. $a=-1-b$ ile ikincisi $b=\frac{\mu_3+1}{\mu_2-1}$ verir, buradan:

```math
MP_3=P_3-\left(1+\frac{\mu_3+1}{\mu_2-1}\right)L_1+\frac{\mu_3+1}{\mu_2-1}\,L_2 .
```

Bu, terimleri $L_1$ ve $L_2$'ye göre düzenlenmiş haliyle $b=3$ için (14.21)'dir.

**14.5** Yeni bilinmeyen $q$, $\mathbf x_1$ olsun. $i$ ölçüsünün öteki bilinmeyenler için satırı $\mathbf a_i^\top$, $q$ için elemanı 1, ağırlığı $w_i$'dir. Başka hiçbir ölçü $q$'yu içermez. Demek ki $N_{11}=w_i$, $\mathbf N_{12}=w_i\mathbf a_i^\top$ ve $b_1=w_iy_i$. İndirgenmiş (4.32) sistemi şöyledir:

```math
\Bigl(\sum_kw_k\mathbf a_k\mathbf a_k^\top-w_i\mathbf a_i\mathbf a_i^\top\Bigr)\hat{\mathbf x}_2=\sum_kw_k\mathbf a_ky_k-w_i\mathbf a_iy_i .
```

$i$ ölçüsünün katkıları geri çıkarılmıştır. Bu, o ölçünün hiç bulunmadığı sistemdir.

**14.6** Yedi uydu ve dört bilinmeyen: redundancy 3. İki uydu çıkarılırsa geriye beş uydu kalır ve redundancy 1 olur. O zaman kalanların uyuşması tek bir koşuldan ibarettir ve çıkarılabilecek 21 farklı çift vardır. Yanlış bir çiftin bu koşulu sağlama olasılığı fazla büyüktür. Alıcı duruyorsa tek bilinmeyen vardır. Beş uydunun redundancy'si 4'tür ve dört koşul rastlantıyla sağlanmaz.

**14.7** Bir milisaniye $1\ 602\ 000+562.5 k$ çevrimdir. Bu, çift $k$ için tam sayıdır, tek $k$ için yarım çevrim içerir. Onarım fazlara metre cinsinden, tam eksik olan değeri ekler; dolayısıyla bunun önemi yoktur. Onarım yapılmazsa atlama anında bütün uyduların ambiguity'leri yeniden başlatılır. O zaman tek $k$'li uydularda yeni ambiguity bir tam sayı artı yarımdır. Tam sayı bekleyen bir ambiguity çözümü bu uydularda başarısız olurdu.

**14.8** Her durum için 1000 simülasyonda `time_difference_slips(z, v, limit, moving)` doğru çifti şu oranlarda buldu:

| uydu sayısı | hareketli alıcı | duran alıcı |
|---|---|---|
| 8 | %78 | %100 |
| 12 | %99 | %100 |

Kalan durumlarda, veriyi sınırlar içinde aynı derecede iyi açıklayan başka bir çift (ya da tek bir uydu) seçti. Sekiz uydudan ikisi çıkarılınca redundancy yalnızca 2'dir ve küçük slip'ler görünürdeki hareketin içinde kısmen gizlenir. Alıcının hareket etmediğini bilmek, dört ek uydudan daha değerlidir.

## 15. bölüm

**15.1** $\alpha=1575.42^2/(1575.42^2-1176.45^2)=2.261$, $\beta=-1.261$, gürültü çarpanı $\sqrt{\alpha^2+\beta^2}=2.59$, $\lambda_{NL}=299.792/(1575.42+1176.45)=10.89$ cm. Frekanslar birbirinden L1 ile L2'ye göre daha uzaktır. İyonosfer gecikmeleri birbirinden daha çok ayrılır ve kombinasyon gürültüyü daha az büyütür: 2.98 yerine 2.59 kat.

**15.2** Ölçüler: $16\cdot2=32$. Bilinmeyenler: 3 koordinat, 1 saat, 1 sistemler arası bias, 1 zenit ıslak gecikmesi, 16 ambiguity, toplam 22. Redundancy 10'dur. Bunun tamamı koddadır: 6 bilinmeyen için 16 kod ölçüsü vardır, 16 faz ise 16 ambiguity'yi belirler. İkinci epokta 32 ölçü eklenir, yeni bilinmeyen ise yalnızca saattir (ıslak gecikmenin ve sistemler arası bias'ın random walk'ları neredeyse sabittir). Redundancy 31 artar.

**15.3** Süreç gürültüsü bir saatte $10^{-4}\sqrt{3600}=6$ mm'ye (bir sigma) izin verir. Cephe gecikmeyi beş sigma kaydırır. Filtre değişimi yine de izler, çünkü bir saatin çok sayıdaki ölçüsü süreç gürültüsüne ağır basar; ama gecikerek izler ve bu süre boyunca yükseklik bozulur. On kat küçük gürültüyle değişim neredeyse tümüyle bastırılır. Filtre 3 cm'lik zenit gecikmesini başka bir yere koymak zorunda kalır. Bu miktar yüksekliğe (hiç modellenmeyen bir gecikmede mm başına yaklaşık 3 mm'ye kadar) ve alçak uyduların residual'larına gider.

**15.4** Faz denkleminde saatin de ambiguity'nin de katsayısı 1'dir, dolayısıyla $+k-k=0$: öngörülen fazlar hiç değişmez. Kod denkleminde yalnızca saat vardır, bu yüzden öngörülen kodlar $k$ kadar değişir. $k$'yı bir ortalama olarak kod belirler. 1.5 m'lik $100\cdot8=800$ bağımsız değerle: $\sigma_k=1.5/\sqrt{800}=5.3$ cm. 15.8 kısmındaki tek tek ambiguity'lerin $\sigma$'sı da bu büyüklüktedir.

**15.5** Model anteni nokta işaretinin üstünde 5 cm eksik yüksekliğe koyar. Ölçüler antenin konumunu belirler; bu yüzden nokta işareti 5 cm yüksek çıkar. Residual'lar hiçbir şey göstermez, çünkü sabit bir yükseklik ofsetinin izi, yüksekliğin izinin tam aynısıdır.

**15.6** $(-\dot u t_i, -1)$ satırlarıyla normal matris şudur:

```math
\mathbf N=\frac1{\sigma_L^2}\begin{pmatrix}\dot u^2\sum t_i^2&\dot u\sum t_i\\ \dot u\sum t_i&n\end{pmatrix}.
```

$A$ yok edilince geriye $\frac{\dot u^2}{\sigma_L^2}\bigl(\sum t_i^2-\tfrac1n(\sum t_i)^2\bigr)=\frac{\dot u^2}{\sigma_L^2} n\mathrm{var}(t)$ kalır. $t$ uzunluğundaki bir aralıkta eşit aralıklı çok sayıda değerin varyansı $t^2/12$'dir. Buradan $\sigma_\delta^2=12 \sigma_L^2/(\dot u^2t^2n)$ çıkar. Örnekleme aralığı sabitse $n\propto t$, dolayısıyla $\sigma_\delta^2\propto t^{-3}$ olur.

**15.7** Sistemler arası bias için bir sütun (süreç gürültüsü $10^{-3}$ m/√s) ve 24 ambiguity eklenir. Farklı başlangıç zamanlarının ortalaması 30 dakika sonra bir uydu sistemiyle 4.4 / 2.4 / 6.8 cm, iki uydu sistemiyle 3.3 / 1.7 / 4.0 cm verir (doğu, kuzey, yukarı): 1.3, 1.4 ve 1.7 kat iyileşme. 30 dakika için gerçek veriden bulunan çarpanlar 58.5/30.8 = 1.9, 20.9/13.8 = 1.5 ve 44.5/31.4 = 1.4'tür. Yalnızca uydu sayısının artması yaklaşık $\sqrt2=1.4$ verirdi.

**15.8** Üç saat, smoother ile kinematik olarak bir kez wind-up düzeltmesiyle, bir kez de onsuz işlenince konumlar 20, 4 ve 16 mm farklı çıkar (doğu, kuzey, yukarı için RMS). Statik modda farklar 17, 10 ve 7 mm idi. Etkiler aynı mertebededir; kinematik modda her epok kendi anının hatasını izler. Bütün uydular için aynı olan bir wind-up hatası, örneğin alıcı anteni döndüğü için, alıcı saatine gider ve konuma zarar vermez.

## 16. bölüm

**16.1** L1, L2 ve L5 için $\mu=1,\ 1.6469,\ 1.7933$ ve TECU başına $40.308\times10^{16}/f^2=0.162,\ 0.267,\ 0.291$ m. 15°'de mapping fonksiyonu $1/\sqrt{1-(0.934\cos15^\circ)^2}=2.32$, gecikme $60\cdot2.32\cdot0.291=40.5$ m olur.

**16.2** Harita $I=12\cdot0.162=1.95$ m verir ve mapping fonksiyonu zenit yakınında 1'dir. Dolayısıyla $d=\tilde I-I=-2.3-1.95=-4.25$ m. (16.3)'e göre $b_{r,2}-b_{r,1}=(\mu_2-1) d=0.647\cdot(-4.25)=-2.75$ m, yani $-9.2$ ns. Haritanın yaklaşık 3 TECU'luk belirsizliği $d$'yi 0.5 m belirsiz yapar.

**16.3** $\alpha=\mu_2/(\mu_2-1)$ ve $\beta=-1/(\mu_2-1)$ ile $\alpha+\beta=1$ ve $\alpha+\beta\mu_2=0$ olur. Buradan $\alpha P_1+\beta P_2=g+c dt_r+\alpha b_{r,1}+\beta b_{r,2}+(\alpha+\beta\mu_2)I=g+c dt_r+\dfrac{\mu_2b_{r,1}-b_{r,2}}{\mu_2-1}=g+\tilde t$ çıkar.

**16.4** $\mathbf A$'nın satırları $(1,\mu_j)$'dir. Normal matris $\mathbf N=\mathbf A^\top\mathbf A$ ile ağırlıklar $\mathbf N^{-1}\mathbf A^\top$'nin ilk satırıdır:

```math
\mathbf N=\begin{pmatrix}3&\sum\mu\\ \sum\mu&\sum\mu^2\end{pmatrix},\qquad
w_j=\frac{\sum\mu^2-\mu_j\sum\mu}{3\sum\mu^2-(\sum\mu)^2} .
```

$j$ üzerinden toplam $\bigl(3\sum\mu^2-(\sum\mu)^2\bigr)/\bigl(\dots\bigr)=1$ ve $\sum w_j\mu_j=\bigl(\sum\mu^2\sum\mu-\sum\mu\sum\mu^2\bigr)/(\dots)=0$ olur. L1, L2 ve L5 için ağırlıklar $2.327,\ -0.360,\ -0.967$, gürültü çarpanı $\sqrt{\sum w_j^2}=2.55$'tir.

**16.5** $\sigma_G^2=\tfrac14(\sigma_P^2+\sigma_L^2)\approx\tfrac14\sigma_P^2$. İyonosfer biliniyorsa en iyi kombinasyon, $a=\sigma_L^2/(\sigma_P^2+\sigma_L^2)\approx10^{-4}$ ile ağırlıklı ortalamadır: pratikte yalnızca faz. (Fazın ambiguity'si yine vardır; burada söz konusu olan gürültüdür.)

**16.6** Saatte 4 TECU, saatte 0.65 m ya da 0.18 mm/s eder: 30 s'de 5 mm, 300 s'de 54 mm. 20 mm/√s'lik random walk 110 mm ve 346 mm'ye izin verir. Sabahki yükselişten gelen değişim bu sınırların çok içindedir; uyduların hareketinden gelen değişim daha büyüktür.

**16.7** (16.10)'dan $g_{k-1}=I_{k-1}-M_{k-1}-t_{k-1}o$. Bunu $I_k=M_k+t_ko+\varphi g_{k-1}+w_k$ içine koyup $o$'lu terimleri toplayınca (16.12) elde edilir. $\tau\to\infty$ için $\varphi=1$ ve $\mathrm{var}(w)=0$: $I_k=I_{k-1}+(M_k-M_{k-1})+(t_k-t_{k-1}) o$. Gecikme, haritanın değişimlerini ofsetle ölçeklenmiş olarak tam izler ve her uydunun başlangıçtaki farkı sabit kalır. $\tau\to0$ için $\varphi=0$: tam varyansla $I_k=M_k+t_ko+w_k$. Her epok haritayı yeniden, bağımsız bir ölçü olarak kullanır.

**16.8** 10 dakika sonra standart sapmalar 17.0 / 10.2 / 37.0 cm yerine 6.4 / 6.4 / 23.6 cm'dir (altı başlangıç zamanının ortalaması): 2.7, 1.6 ve 1.6 kat iyileşme. İlk epokta çarpan yaklaşık 4'tür. $A_1-A_2$ bilinince fazlar iyonosferi doğrudan, milimetrelik gürültüyle verir: $L_1-L_2-(A_1-A_2)=(\mu_2-1)I$. O zaman iki kod da düzeltilebilir ve ortalamalarının gürültüsü $2.98 \sigma$ yerine $\sigma/\sqrt2$ olur: $2.98\sqrt2=4.2$. Ionosphere-free kod ve faz artık $A_1-A_2$ içermez, bu yüzden onu bilmek bunları değiştirmez; bu bilgiyi üçüncü bir kombinasyonla geri getirmek gerekirdi. (`combined=True` ile yapılan simülasyonda hiçbir şey iyileşmez.)

```py
# the changes of the function run; everything else as printed in the chapter
    for i in range(n):
        a, b = 6 + n + i, 6 + 2 * n + i
        Q[a, b] = Q[b, a] = 3600.0
        Q[a, a] = Q[b, b] = 3600.0 + 1e-6
    x[6 + n:6 + 2 * n], x[6 + 2 * n:] = N[:, 0], N[:, 1]        # after N has been drawn
```

## 17. bölüm

**17.1** Bir epokun ölçüleri, konum için aynı $\mathbf G$ tasarım matrisine sahip $f$ kod ve $f$ faz vektörüdür. Tam sayılar biliniyorsa bunların hepsi birer uzaklıktır ve konumun normal matrisi ölçüler üzerinden bir toplamdır. Tersi şudur:

```math
\mathbf Q_{\check b}=\frac1f\left(\frac1{\sigma_P^2}+\frac1{\sigma_L^2}\right)^{-1}(\mathbf G^\top\mathbf C^{-1}\mathbf G)^{-1}.
```

Float çözümde her faz vektörünün kendi ambiguity vektörü $\lambda_j\mathbf a_j$ vardır. Bu ambiguity'lerin tasarım matrisi $\lambda_j\mathbf I$ tersinirdir; dolayısıyla her faz vektörü yalnız ambiguity'lerle açıklanabilir. İndirgenmiş normal denklemlerde (4. bölüm) faz kısmı tümüyle çıkarılmış olur. Geriye yalnız kod kalır:

```math
\mathbf Q_{\hat b}=\frac{\sigma_P^2}f(\mathbf G^\top\mathbf C^{-1}\mathbf G)^{-1}.
```

Varyansların oranı $\sigma_P^2(1/\sigma_P^2+1/\sigma_L^2)=1+\sigma_P^2/\sigma_L^2$ olur. 0.3 m ve 3 mm için standart sapmaların oranı 100.005'tir.

**17.2** En yakın tam sayıya uzaklık 0.31'dir. $\sigma=0.12$ ile (17.29)'daki olasılık oranı $\exp(0.38/0.0288)=\exp(13.2)$, yani yaklaşık 540 000'e 1'dir. Genel olarak yuvarlama $\mathrm{erf}(0.5/(0.12\sqrt2))=0.99997$ olasılıkla doğrudur. $\sigma=0.4$ ile oran yalnızca $\exp(1.19)=3.3$'e 1'dir ve yuvarlama durumların %79'unda doğrudur.

**17.3** $\ell=0.070/0.050=1.4$, $d_2=0.050$, $d_1=0.101-0.098=0.003$. $\mu=1$ ile Gauss adımı: $\ell=0.4$. Yer değiştirme: $d_2'=0.003+0.16\times0.050=0.011$ değeri 0.050'den küçük, evet; $d_1'=0.003\times0.050/0.011=0.01364$ ve $\ell'=0.4\times0.050/0.011=1.818$. $\mu=2$ ile Gauss adımı: $\ell=-0.182$. Yer değiştirme: $0.01364+0.0331\times0.011=0.014$ değeri 0.011'den büyük, hayır. Sonuç şudur:

```math
\mathbf Z^\top=\begin{pmatrix}-2&3\\1&-1\end{pmatrix},\qquad \mathbf Q_{\hat z}=\begin{pmatrix}0.014&-0.002\\-0.002&0.011\end{pmatrix}.
```

Korelasyon 0.985'ten $-0.16$'ya iner. Bootstrapping başarı oranı 0.975 idi (koşullu standart sapmalar 0.055 ve 0.224 çevrim), şimdi 0.99998'dir (0.117 ve 0.105 çevrim).

**17.4** Dönüşümün satırları $(4,-5)$ ve $(1,-1)$, determinantı $-4+5=1$'dir; demek ki izin verilen bir dönüşümdür. Tersi: $N_2=4z_2-z_1$ ve $N_1=5z_2-z_1$. Dalga boyları $c/(4f_1-5f_2)=1.83$ m ve $c/(f_1-f_2)=0.862$ m'dir. Birincinin uzun dalga boyu bedava değildir: iki fazın gürültüsü ve iyonosfer büyük çarpanlarla çarpılır.

**17.5** Float değer herhangi bir tam sayıya $x_0=0.366$ çevrimden yakınsa test kabul eder. $\sigma=0.5$ için doğru tam sayı $\mathrm{erf}(x_0/(\sigma\sqrt2))=0.536$ olasılıkla, yanlış bir tam sayı ise şu olasılıkla kabul edilir:

```math
2\sum_{n\ge1}\left[\Phi\left(\frac{n+x_0}\sigma\right)-\Phi\left(\frac{n-x_0}\sigma\right)\right]=0.200 .
```

Toplam olarak %73.5 kabul edilir ve bunların 0.200/0.735 = %27'si yanlıştır. $\sigma=0.1$ için test %99.97'sini kabul eder ve bunların yalnızca yaklaşık $2\times10^{-10}$ kadarı yanlıştır. Aynı eşikle aynı test bir durumda tehlikeli, öbüründe gereksizdir.

**17.6** *İkinci ambiguity'den başlayarak:* $\check a_2=3$, $\hat a_{1|2}=5.55-1.3\times0.42=5.004$, sonuç $(5,3)$ olur. *Birinciden başlayarak:* $\check a_1=6$; çarpan şimdi 0.130/0.173 = 0.751'dir, $\hat a_{2|1}=3.42+0.751\times0.45=3.758$, sonuç $(6,4)$ olur. Bootstrapping iki farklı yanıt verir. Integer least squares (tam sayı en küçük kareler) ise ikinci dereceden bir formu en küçük yapar. Ambiguity'lerin yerini değiştirmek yalnızca terimlerin yazılış sırasını değiştirir, dolayısıyla minimum aynı kalır: karesel uzaklığı 1.77 olan $(5,3)$; $(6,4)$ için bu 26.5'tir.

**17.7** $\mathbf D$, $\mathbf A_b$, $\mathbf A_a$ ve $\mathbf R$ matrislerini `model` fonksiyonundaki gibi, ama `u`'nun ilk $m$ satırıyla kurun ve `success(decorrelate(Qa)[2])` çağrısını yapın:

| uydu sayısı | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|
| tek frekans | 0.002 | 0.013 | 0.045 | 0.102 |
| iki frekans | 0.340 | 0.893 | 0.980 | 0.991 |

İkinci frekans, üç ek uydudan çok daha fazla yardımcı olur.

**17.8** Tersini almadan önce normal matrisin ilk üç köşegen elemanına $1/0.02^2$ ekleyin. Ambiguity'lerin standart sapmaları 3 - 7 çevrimden 0.10 - 0.21 çevrime iner ve tek frekanslı başarı oranı 0.10'dan 0.99996'ya çıkar. Bir alıcı sinyalleri bir an yitirir ama konumu hâlâ santimetre düzeyinde bilinirse, örneğin duruyorsa ya da kesintiyi bir ataletsel algılayıcı köprülüyorsa, tam sayılar tek bir epoktan yeniden bulunabilir.

## 18. bölüm

**18.1** (18.5)'e göre $\mathbf e$'nin yalnızca, uydudan bakıldığında, baz boyunca uzanan kısmı etkilidir: hata, $\mathbf b$'nin bakış doğrultusuna dik kısmına paralel olmalıdır. Bakış doğrultusundaki ya da ikisine birden dik olan bir hata yok olur. $\rho$ = 21 000 km ile $b/\rho$ çarpanı 5 km için $2.4\times10^{-4}$ olur. Hatalar en çok 0.36 mm, 3.6 mm ve 36 mm'dir. 500 km'de 1 mm için yörünge, 1 mm çarpı 21 000/500, yani 42 mm doğrulukta olmalıdır. Hassas yörüngeler bunu sağlar.

**18.2** 1 numaralı uyduya göre:

```math
\mathbf D=\begin{pmatrix}-1&1&0&0\\-1&0&1&0\\-1&0&0&1\end{pmatrix},\qquad \sigma^2\mathbf D\mathbf D^\top=\begin{pmatrix}32&16&16\\16&32&16\\16&16&32\end{pmatrix}\text{mm}^2.
```

Bu farklar $d_2,d_3,d_4$ olsun. 3 numaralı uyduya göre farklar $x_1-x_3=-d_3$, $x_2-x_3=d_2-d_3$ ve $x_4-x_3=d_4-d_3$ olur, buradan:

```math
\mathbf M=\begin{pmatrix}0&-1&0\\1&-1&0\\0&-1&1\end{pmatrix},\qquad \det\mathbf M=1 .
```

Yeni farkların kovaryans matrisi $\mathbf M(\sigma^2\mathbf D\mathbf D^\top)\mathbf M^\top$, yine köşegeninde 32, öteki yerlerinde 16 bulunan matristir. Böyle olmak zorundadır, çünkü hiçbir uydunun ayrıcalığı yoktur.

**18.3** 0.8 ms içinde uzaklık en çok 800 m/s çarpı 0.0008 s, yani 0.64 m değişir. Yükselen bir uyduda uzaklık azalır, alçalan bir uyduda artar, arkın en yüksek noktasında ise değişmez. Saat parametresi bütün uydular için tek bir sayıdır. Bu hataların yalnızca ortalamasını üstlenir; uydular arasında bir metreye varan farklar kalır.

**18.4** Matris tersi lemması (4.39), tek bir $\mathbf m$ sütunu için şunu verir:

```math
\mathbf R^{-1}=\frac1{\sigma_L^2}\left(\mathbf I-\frac{\sigma_I^2\,\mathbf m\mathbf m^\top}{\sigma_L^2+\sigma_I^2\,\mathbf m^\top\mathbf m}\right).
```

$\mathbf 1^\top\mathbf 1=2$, $\mathbf 1^\top\mathbf m=1+\mu$ ve $\mathbf m^\top\mathbf m=1+\mu^2$ ile (18.13) bulunur. $\sigma_I=0$ için köşeli parantez 2'dir. $\sigma_I\to\infty$ için $2-(1+\mu)^2/(1+\mu^2)=(\mu-1)^2/(1+\mu^2)$ olur, bu da (18.14)'tür. $\sigma_g=\sigma_L$ olması için köşeli parantez 1 olmalıdır, yani $\sigma_I^2(1+\mu)^2=\sigma_L^2+\sigma_I^2(1+\mu^2)$. Buradan $2\mu\sigma_I^2=\sigma_L^2$ ve $\sigma_I=\sigma_L/\sqrt{2\mu}=1.65$ mm çıkar. 3 mm/km ile bu, 550 m'lik bir baza karşılık gelir.

**18.5** `fit(lambda s, x, b, sin_e: 0.001 / sin_e, base, frame, 0 * frame[0], mask)` yükseklik için 3.7 mm (5°), 3.2 mm (10°), 2.8 mm (15°) ve 1.9 mm (30°), yatay bileşenler için en çok 0.1 mm verir. Alçak uydular büyütmeyi artırır. Yine de yararlıdırlar, çünkü zenit gecikmesinin kestirilmesini mümkün kılarlar.

**18.6** Yanlış anten yüksekliği, antenin düşey yönde sabit bir kaymasıdır. Bütün ölçülere kusursuz uyar: yazılım antenin konumunu doğru belirler, ardından yanlış yüksekliği çıkarır. Tam sayılar, ratio değeri, residual'lar ve standart sapmalar eskisi kadar iyidir. Nokta işaretinin koordinatları 0.45 m aşağıda çıkar. Hatayı yalnızca dışarıdan gelen bilgi ortaya çıkarır: başka bir anten yüksekliğiyle ikinci bir kurulum, bilinen bir nokta ya da başka bazlarla kurulan kapanma ([22. bölüm](22-network-adjustment.md)).

**18.7** Kod ve faz farklarının yalnızca ilk sütununu, $\mathbf W$ ve $\mathbf A$'da her türden birer bloğu ve ambiguity'ler için $\lambda_1\mathbf I$'yı kullanın. Belki şaşırtıcıdır ama 360 epokun hepsi doğru çıkar (en büyük hata yükseklikte 13 mm), oysa float konumun RMS değeri 18, 22 ve 48 cm'dir. 342 epok ratio test'i geçer ve bunların hiçbiri yanlış değildir. 0.3 m ve 3 mm ile hesaplanan formal başarı oranı, dokuz uydulu tipik bir epokta yalnızca %36'dır. Ama gerçek gürültü çok daha küçüktür. Gözlenen saçılmaya uyan 0.12 m kod ve 1 mm faz gürültüsüyle formül tipik bir epok için %99.9 verir. Bir başarı oranı, ancak varsayılan standart sapmalar kadar iyidir. Sokakta, basit bir antenle sayılar farklı olurdu.

**18.8** `one_epoch` içinde rover için `calculated` fonksiyonuna `t - np.timedelta64(4, "ms")` zamanını verin, base'in zamanına dokunmayın ve rover'ın kodundan ve (metre cinsinden) fazından `C * 0.004` çıkarın. Konumlar $10^{-7}$ m'den az değişir: bütün uyduların kodu ve fazı aynı miktarda değişir, dolayısıyla ikili farklar aynı kalır; (18.18)'deki gönderilme anları da aynıdır. Yalnızca zaman etiketi değiştirilirse uydular yanlış yerlerde hesaplanır ve mesafeler 3 m'ye kadar yanlış olur. Float konumlar 4.7 m'ye kadar, "fixed" konumlar 10 m'ye kadar değişir ve ratio medyanı 44'ten 1.1'e düşer.

**18.9** Antenler omurgaya dik dizildiğinde vektör sancağa bakar; yönü heading'i (artı 90°), eğimi roll'u verir. Heading: $0.002/12$ rad = 0.010°. Roll: $0.005/12$ rad = 0.024°. Gemi 0.5 ms içinde omurga yönünde 5 mm ilerler; bu, söz konusu vektör için yanaldır: heading $0.005/12$ rad = 0.024° yanlış olur, yani standart sapmasının iki katından fazla. Antenler omurga boyunca dizilmişse 5 mm yalnızca uzunluğu değiştirir. Heading doğru kalır.

## 19. bölüm

**19.1** $\lambda_{NL}=c/(f_1+f_2)=10.77$ cm, $\lambda_{WL}=c/(f_1-f_2)=81.4$ cm, $\beta_{WL}=cf_2/(f_1^2-f_2^2)=35.3$ cm. Wide-lane bir birim yanlışsa narrow-lane $\beta_{WL}/\lambda_{NL}=f_2/(f_1-f_2)=3.278$ çevrim değişir. Kesirli kısım 0.28 çevrim, yani 3 cm'dir. Bu, float çözüm yaklaşık 0.1 çevrim kadar iyi olduğunda fark edilir; yani GPS L1/L2'dekinden (0.47) daha geç, ama durum E1/E5a'dakinden (0.05) iyidir.

**19.2** Bias çıkarılır: $12.36+0.72=13.08$, dolayısıyla $\nabla N_{WL}=13$. Sonra $\beta_{WL}\nabla N_{WL}=0.37748\times13=4.9073$ m ve $(6.442-4.9073-0.031)/0.106953=14.06$, dolayısıyla $\nabla N_1=14$ bulunur. Fixed değer $14\times0.106953+4.9073+0.031=6.4356$ m'dir, float değerden 6 mm küçüktür.

**19.3** (19.7)'deki köşeli parantez bir faz kısmından ve bir kod kısmından oluşur. $\mu_1=1$ ve $\mu_2=f_1^2/f_2^2$ ile bunlar şu kadar değişir:

```math
\frac{-f_1\mu_1g+f_2\mu_2g}{f_1-f_2}=\frac{f_1}{f_2}\cdot\frac{f_1-f_2}{f_1-f_2}\,g=\frac{f_1}{f_2}\,g,\qquad
\frac{f_1\mu_1g+f_2\mu_2g}{f_1+f_2}=\frac{f_1}{f_2}\cdot\frac{f_2+f_1}{f_1+f_2}\,g=\frac{f_1}{f_2}\,g .
```

Fark sıfırdır. Ionosphere-free kombinasyonlarda değişim $\pm(\alpha_1\mu_1+\alpha_2\mu_2)g$ olur ve $\alpha_1+\alpha_2f_1^2/f_2^2=(f_1^2-f_1^2)/(f_1^2-f_2^2)=0$'dır.

**19.4** Yeni saat, eskisinden (metre cinsinden) $d^s$ çıkarılmış hali olsun. Üstü çizgili yazılan yeni saatle denklemler şöyledir:

```math
\begin{aligned}
L_{IF}&=\rho+c\,d\tilde t_r-c\,d\bar t^s+T+\lambda_{NL}N_1+\beta_{WL} N_{WL}+d_r,\\
P_{IF}&=\rho+c\,d\tilde t_r-c\,d\bar t^s-d^s+T .
\end{aligned}
```

Faz artık uydu bias'ı içermez, kod residual'ında ise $-d^s$ vardır. Tam narrow-lane dalga boyları $N_1$'e aktarılabilir; dolayısıyla $d^s$ en çok yarım narrow-lane, yani 5 cm'dir. Ionosphere-free kodun gürültüsü yaklaşık bir metredir ve çözümdeki ağırlığı küçüktür. Bu yüzden 5 cm zarar vermez.

**19.5** Uzaklık 0° nadir açısında 40.0 mm, 14°'de $40\cos14^\circ=38.8$ mm değişir. Yaklaşık 39.4 mm'lik ortak kısım her uydu için bir sabittir. Float ambiguity bunu üstlenir. Tam sayılar için ise bu 0.37 narrow-lane çevrimidir ve sonucu bozar. Geriye $\pm0.6$ mm kalır; bunu hiçbir float çözüm göstermezdi.

**19.6** $(0.25/0.10)^2=6.25$ bağımsız değer gerekir. (4.26)'ya göre, $q=e^{-\Delta t/\tau}$ ile, $\Delta t$ aralıklı $m$ değer $m(1-q)/(1+q)$ bağımsız değere, yani yaklaşık $m\Delta t/(2\tau)$ değere denktir. Demek ki süre 10 dakikanın 6.25 katı, yaklaşık bir saat olmalıdır. 0.12 çevrimlik yüksek bir uydu için çeyrek saat yeter.

**19.7** 50 tekrarda, kestirilen bias'ların saçılması (wide-lane / narrow-lane, çevrim) 3 istasyonla yaklaşık 0.040 / 0.036, 10 istasyonla 0.020 / 0.024, 30 istasyonla 0.012 / 0.013 ve 100 istasyonla 0.007 / 0.008 oldu. İstasyon sayısının kareköküyle azalır. (Gerçek değerlerle karşılaştırırken $m$ çevrim farklı bir wide-lane bias'ına, $m\beta_{WL}/\lambda_{NL}$ kadar farklı bir narrow-lane bias'ının karşılık geldiğini unutmayın.) Yalnızca $w$ bir çevrim artırılırsa bütün $N_{WL}$ değerleri bir azalır, narrow-lane değerleri 3.53 çevrim kayar ve eski $d$ ile tam sayılardan neredeyse yarım çevrim uzakta kalırlar. Hiçbir kullanıcı bu çiftle bir narrow-lane ambiguity'yi çözemezdi.

**19.8** İki fazdaki eşit bir hata, wide-lane fazına $(f_1-f_2)/(f_1-f_2)=1$ çarpanıyla girer. Wide-lane $0.027/\lambda_{WL}=0.03$ çevrim değişir; bunu kimse fark etmezdi. Narrow-lane ise $(\alpha_1+\alpha_2)0.027/\lambda_{NL}=0.25$ çevrim değişir. 19.9 kısmındaki şekilde bu uydu, ötekilerden çeyrek çevrim uzakta, tek başına dururdu. Anten ofsetindeki 27 mm'lik bir değişiklik bu büyüklükte bir hata doğurur.

## 20. bölüm

**20.1** (20.1)'den: $-4$ numaralı kanalda $f_1=1599.7500$ MHz ve $f_2=1244.2500$ MHz'dir. Dalga boyları $\lambda_1=18.7400$ cm, $\lambda_2=24.0942$ cm, wide-lane $c/(355.5\ \mathrm{MHz})=84.330$ cm, narrow-lane $c/(2844\ \mathrm{MHz})=10.5412$ cm olur. $+6$ numaralı kanalda: $f_1=1605.3750$ MHz, $f_2=1248.6250$ MHz, $\lambda_1=18.6743$ cm, $\lambda_2=24.0098$ cm, wide-lane 84.034 cm, narrow-lane 10.5043 cm. Bütün dalga boyları aynı çarpanla, $2854/2844=1.0035$ ile farklıdır, çünkü $f_1$ ve $f_2$ aynı $1+k\delta$ çarpanını içerir.

**20.2** (20.8)'e göre hata G1'de $M\lambda_0\delta(k_i-k_r)=40\cdot0.0657\cdot8=21.0$ mm, G2'de $40\cdot0.0845\cdot8=27.0$ mm'dir. Çevrim olarak ikisi de 0.112'dir: çevrim cinsinden hata yaklaşık $M\delta(k_i-k_r)$ kadardır ve banda bağlı değildir. (a) Sorun olmaz: hata kanal numarasıyla doğrusaldır ve kestirilen eğim bunu üstlenir; eğim kanal başına $40\cdot0.0657=2.6$ mm değişir. (b) Evet: 0.11 çevrim gürültünün birkaç katıdır ve tam sayıları belirsizleştirir; aralarında 13 kanal bulunan uydularda 0.18 çevrim olur. Koddan hesaplanan bir datum, kod ile faz arasında bir kayıklık yoksa, normalde birkaç çevrimden fazla yanlış olmaz.

**20.3** Birinci alıcı rover olsun. (20.16)'ya göre $\gamma=-\delta(-71.94-0)=+25.26$ mm/kanal bulunur. Datum $71.94/0.187136=384.4$ çevrim kayıktır. G1'de yarım çevrim 93.6 mm'dir ve buna $93.6/25.26=3.7$ kanalda ulaşılır: dört kanallık uzaklıktan başlayarak en yakın tam sayı yanlış tam sayıdır.

**20.4** Çevrim olarak (20.13), $q_i=2848+k_i$ ile $\phi_i=N_i+q_id/\Lambda+\gamma k_iq_i/\Lambda$ biçimindedir. (20.11) katsayıları $\sum c_i=0$ ve $\sum c_ik_i=0$ koşullarını sağlar; buradan $\sum c_iq_i=2848\sum c_i+\sum c_ik_i=0$ olur ve $d$ yok olur. Bias için:

```math
\frac{\gamma}{\Lambda}\sum_ic_ik_i(2848+k_i)=\frac{\gamma}{\Lambda}\left(2848\sum_ic_ik_i+\sum_ic_ik_i^2\right)=\frac{\gamma}{\Lambda}\sum_ic_ik_i^2
```

$-7,0,6$ kanalları için katsayılar $-6,13,-7$ ve $\sum c_ik_i^2=-6\cdot49-7\cdot36=-546$ olur. $\gamma=0.025$ m ve $\Lambda=532.96$ m ile kalan miktar $-0.026$ çevrimdir; bu, kombinasyonun gürültüsünden, yani tek bir fazınkinin $\sqrt{36+169+49}=16$ katından çok daha küçüktür. Eğim ne olursa olsun kombinasyon bir tam sayıdır. Arama için bunun anlamı şudur: üç uyduyla, yanlış bir çözümü yalanlayabilecek böyle tek bir kombinasyon vardır; $m$ uyduyla $m-2$ tane olur. $J$'nin bir minimumunun derin olup olmadığına bu kombinasyonlar karar verir. Eğimin kendisi ise ancak (20.12)'deki $M$ ve $n$ seçimiyle birlikte belirlenir.

**20.5** $\bar y_1$ ilk $n_1$ değerin, $\bar y_2$ bütün $n_2$ değerin ortalaması olsun; her değerin varyansı $\sigma^2$'dir. Ek değerlerin ortalaması $\bar y'$ ile $\bar y_2=(n_1\bar y_1+(n_2-n_1)\bar y')/n_2$ ve $\bar y_1-\bar y_2=\frac{n_2-n_1}{n_2}(\bar y_1-\bar y')$ yazılır. Sağdaki iki ortalama birbirinden bağımsızdır:

```math
\mathrm{Var}(\bar y_1-\bar y_2)=\left(\frac{n_2-n_1}{n_2}\right)^2\left(\frac{\sigma^2}{n_1}+\frac{\sigma^2}{n_2-n_1}\right)
=\left(\frac{n_2-n_1}{n_2}\right)^2\frac{n_2\,\sigma^2}{n_1(n_2-n_1)}=\frac{(n_2-n_1)\sigma^2}{n_1n_2}=\frac{\sigma^2}{n_1}-\frac{\sigma^2}{n_2}
```

Bu da $Q_1-Q_2$'dir.

**20.6** (20.25)'ten $\dfrac{\beta_{WL}}{\lambda_{NL}}=\dfrac{cf_2}{(f_1-f_2)(f_1+f_2)}\cdot\dfrac{f_1+f_2}{c}=\dfrac{f_2}{f_1-f_2}$. GLONASS'ta $f_1/f_2=9/7$ olduğundan oran her kanal için $7/(9-7)=3.5$'tir. Wide-lane tam sayısı bir birim yanlışsa narrow-lane değeri 3.5 çevrim değişir: kesirli kısmı yarım çevrim kayar ve ambiguity çözülemez; bu, olabilecek en kötü hatadır. İki birim yanlışsa değişim 7 çevrimdir, yani bir tam sayı. O zaman narrow-lane kusursuz görünür, ama tam sayısı 7 birim yanlıştır ve kesirli kısımlarda bunu gösteren hiçbir şey yoktur. ($N_1$ ve $N_2$'nin ikisi de o zaman ionosphere-free kombinasyonu aynı bırakacak biçimde yanlıştır: $9\cdot7-7\cdot9=0$.)

**20.7** (a) Aynı rastgele sayı tohumları (seed) ve 20 epok ile: 4 uydu, 5 mm'lik hatalar: 200 eğimin 7'si yanlış, medyan kontrast 7.2; 12 mm'lik hatalar: 200'de 100 yanlış, kontrast 2.3. 9 uydu: 200'de 0 ve 9 yanlış, kontrast 7.4 ve 2.6. Dokuz yanlış eğim kanal başına 2 mm'den ancak biraz fazla kayıktır, dört uyduyla yanlış çıkanlar ise çoğunlukla 30 ila 40 mm. (b) Çift numaralı kanallardaki dokuz uyduyla eğimlerin yaklaşık yarısı, hepsi de yaklaşık 0.094 m olmak üzere yanlıştır; kontrast 1.1'dir. Bütün $k_i-k_r$ farkları çiftse, $\gamma$'nın *yarım* dalga boyu değişmesi ikili farkları tam çevrimlerle değiştirir. O zaman $J$'nin periyodu (2. özellik) yarıya iner ve bir dalga boyluk aralıkta eşit derecede iyi iki minimum bulunur. Bunu kontrast ele verir: 2.5 isteyen bir kural her durumu reddeder. Çare, kanal numarası tek sayı olan bir uydudur.

**20.8** 4 ve 7 uyduluk iki grup: 10 yerine $3+6=9$ tam sayılı ikili fark. İkinci durumda her alıcı on bir uydusuna da aynı biçimde davranır; iki sinyal arasındaki fark bütün uydular için ortaktır ve ikili farkta yok olur: 10 tam sayı. (Bu, RINEX 3'ün istediği gibi iki sinyalin fazlarının hizalanmış olduğunu varsayar.)

## 21. bölüm

**21.1** (21.2)'ye göre hata en çok $\lVert\mathbf b\rVert/\rho$ çarpı 2 m'dir. $\rho$ = 22 000 km ile: 10 km için 0.9 mm, 100 km için 9 mm, 1000 km için 91 mm. 5 mm'ye 0.005/2 çarpı 22 000 km'de, yani 55 km'de ulaşılır. (Bu, olabilecek en büyük değerdir; genellikle yörünge hatasının yalnızca bir kısmı bakış doğrultusuna dik ve baza paraleldir.)

**21.2** A'nın ağırlığı $30/80=0.375$, düzeltme $0.375\times48=18.0$ mm'dir. Ambiguity bir çevrim yanlışsa A'nın değeri $48+190.3=238.3$ mm, düzeltme 89.4 mm olur. Rover'ın ikili farkı $0.375\times190.3=71.4$ mm, yani bir çevrimin üçte birinden fazla yanlış çıkar. Rover'ın hiçbir tam sayısı bunu üstlenemez.

**21.3** $\mu_2=(1575.42/1227.60)^2=1.6469$. (21.21)'e göre $I=(-62+108)/0.6469=71.1$ mm ve $n=-62+71.1=9.1$ mm. Kod düzeltmeleri L1'de $n+I=80.2$ mm, L2'de $n+\mu_2I=126.2$ mm'dir. Sınama: $n-\mu_2I=9.1-117.1=-108$ mm.

**21.4** Üçgende, $\mathbf x_u=\mathbf x_a$ için (21.17)'nin çözümü $w_a=1$, $w_b=0$'dır, çünkü $\mathbf x_a$ ile $\mathbf x_b$ doğrusal bağımsızdır. Dolayısıyla $\hat e_u=r_a$. Düzlem ise $\mathbf x_a\cdot\hat{\mathbf g}=r_a-\hat v_a$ verir; burada $\hat v_a$, dengelemenin $a$ istasyonundaki residual'ıdır. İkiden fazla yardımcı istasyon varsa bilinmeyenden çok değer vardır ve residual'lar genel olarak sıfır değildir. Aynı şey, (21.14)'e göre kendisi de dengelenmiş bir düzlem olan doğrusal kombinasyon için de geçerlidir. Demek ki iki yöntem de *yumuşatır*: düzlemden sapmaları gürültü sayar. Gerçek gürültü için bu doğrudur, iyonosferdeki bir dalga için yanlıştır. Bir referans istasyonunun hemen yanındaki rover, bu istasyonla çelişen bir düzeltme alır.

**21.5** Ağırlık merkezinde $\mathbf x_u=\frac1{n+1}\sum_i\mathbf x_i$. $\alpha_i=1/(n+1)$ ağırlıkları (21.10)'un iki koşulunu da sağlar. Kareleri toplamı en küçük olan ağırlıklar da bunlardır, çünkü toplam 1'de sabit tutulursa kareler toplamı bütün ağırlıklar eşitken en küçüktür. Çözüm tek olduğundan aranan çözüm budur. Ağırlık merkezi master'ın kendisiyse $\mathbf x_u=\mathbf0$ olur ve (21.16) $\mathbf w=\mathbf0$ verir: master'dan geçen düzlem yalnızca master'ı kullanır. Doğrusal kombinasyon ise bütün istasyonların ortalamasını verir; gürültüsü $\sqrt{n+1}$ kat küçüktür.

**21.6** $A\sin(2\pi x/\Lambda_w)$ dalgasının en büyük eğriliği $q=A(2\pi/\Lambda_w)^2$'dir. $\frac18qD^2=0.02$ m eşitliğinden $D=\sqrt{0.16/q}$ çıkar. (a) $q=4.93\times10^{-5}$ m/km², $D=57$ km. (b) $q=1.18\times10^{-4}$ m/km², $D=37$ km. Dalganın uzunluğu genliğinden daha önemlidir: $D\propto\Lambda_w/\sqrt A$.

**21.7** Ağın tam sayıları 300 epokun 236'sında doğrudur. İyonosfer hatası wide-lane'de L1'dekinden $f_1/f_2=1.28$ kat büyüktür. Bazların ikili farklarında alçak yükseklik açılarında birkaç desimetreye varan hata bulunur. L1'de 34 cm'den, yani wide-lane'de 43 cm'den başlayarak yarım dalga boyuna ulaşılır ve yuvarlama yanlış tam sayıyı bulur. Gerçek bir ağ, zaman içinde filtreleyerek bunun bir kısmından kaçınır. Yalnızca 236 iyi epokla:

| | hataların %95'i bu değerin altında | hepsi 1/4 çevrimin altında | konum |
|---|---:|---:|---:|
| düzeltme yok | 114 mm | %25 | 43.6 mm |
| doğrusal kombinasyon | 64 mm | %47 | 26.6 mm |
| düzlem | 43 mm | %86 | 15.1 mm |
| üçgen | 43 mm | %85 | 15.9 mm |

Rastgele sayılar metindeki gibi `rng = np.random.default_rng(21)` ile üretilmiştir. Kendi tam sayıları doğru olsa bile ağın iyi bir sonuç vereceği garanti değildir.

**21.8** Çarpan, istasyonların ağırlık merkezinde (doğu 14.5 km, kuzey 6.75 km) 0.50'dir: bu $1/\sqrt4$'tür (21.5 alıştırması). Oradan yöne göre 37 ila 61 km uzakta, ağın kenarına yakın yerlerde 1'e ulaşır (A ve C'de 0.90, B'de 1.00'dir). Gridin köşelerinde 5.3'e kadar çıkar. Ağdan dışarı çıkıldıkça düzeltme, hatalar kusursuz doğrusal olsa bile, çok geçmeden, iyileştirmesi beklenen ölçünün kendisinden daha gürültülü olur.

```python
import numpy as np
stations = np.array([[0.0, 0.0], [-20.0, 45.0], [48.0, 22.0], [30.0, -40.0]])
B = np.vstack([np.ones(4), stations.T])
g = np.arange(-150, 151, 1.0)
X, Y = np.meshgrid(g, g)
alpha = np.einsum("ij,jab->iab", np.linalg.solve(B @ B.T, B).T, np.stack([np.ones_like(X), X, Y]))
factor = np.sqrt((alpha ** 2).sum(axis=0))
i = np.unravel_index(factor.argmin(), factor.shape)
print(factor.min(), X[i], Y[i], factor.max())
```

```text
0.5000905031899406 14.0 7.0 5.337359065520938
```

## 22. bölüm

**22.1** Paylar varyanslarla orantılıdır: $1:1:9$. 6 mm'lik kapanma hatasından AB ve AC'ye $6/11=0.5$ mm'şer, BC'ye $54/11=4.9$ mm düşer. Bunu görmek için $v_1^2/\sigma_1^2+v_2^2/\sigma_2^2+v_3^2/\sigma_3^2$ toplamını, $v$'lerin toplamının kapanma hatasına eşit olması koşuluyla en küçük yapın: her $v_i$, $\sigma_i^2$ ile orantılı çıkar. Aynı düşünceyle redundancy sayıları $\sigma_i^2/\sum\sigma^2$ bulunur: $\frac1{11},\ \frac1{11},\ \frac9{11}$. Doğruluğu düşük bir baz, doğruluğu yüksek bazları neredeyse hiç denetlemez.

**22.2** Dengelenmiş yükseklik ortalamadır, standart sapması $4/\sqrt2=2.8$ mm'dir. Residual'lar $\pm12$ mm'dir. Bunların standart sapması $\sigma\sqrt r=4\sqrt{0.5}=2.8$ mm, standartlaştırılmış residual'lar $\pm4.2$ olur. Bu 3.29'un ötesindedir; demek ki bazlardan birinde (ya da A veya B'nin koordinatlarında) bir yanlışlık vardır. Hangisinde olduğuna karar verilemez, çünkü iki değer eşittir. Üçüncü bir baz gerekir.

**22.3** $4\cdot6=24$ bağımsız baz. Bir sabit istasyonla 6 bilinmeyen istasyon vardır, redundancy $3 (24-6)=54$ olur. Bütün çiftler $4\cdot21=84$ baz ve görünüşte $3 (84-6)=234$ değerinde bir redundancy verir. Hesaplanan standart sapmalar $\sqrt{7/2}=1.9$ kat fazla küçük çıkar.

**22.4** $n$ istasyonun tümünün normal matrisi, $\mathbf J\mathbf J=n\mathbf J$ olmak üzere $\mathbf N=\frac1q (n\mathbf I-\mathbf J)$'dir. $\mathbf Q=\frac qn (\mathbf I-\frac1n\mathbf J)$ matrisi (22.6)'ya götüren iki özelliği taşır: $\mathbf N\mathbf Q=\frac1n (n\mathbf I-\mathbf J)(\mathbf I-\frac1n\mathbf J)=\mathbf I-\frac1n\mathbf J=\mathbf I-\mathbf G^\top\mathbf G$ olur ve sütunlarının toplamı sıfırdır, $\mathbf G\mathbf Q=\mathbf 0$. Köşegen elemanı $\frac qn (1-\frac1n)=q\frac{n-1}{n^2}$'dir. Bir sabit istasyonla $\frac{2q}n$ olur, yani yaklaşık iki katı: bu, iki istasyonun farkının varyansıdır, öteki ise merkeze göre varyanstır.

**22.5** Varyansların ortalaması 26 mm², $h=\sqrt{\frac14(36-16)^2+10^2}=14.14$ mm². $\sigma_{\max}=\sqrt{40.14}=6.3$ mm, $\sigma_{\min}=\sqrt{11.86}=3.4$ mm. $\tan2\alpha=20/20$'dir ve iki işaret de artıdır; dolayısıyla $2\alpha=45^\circ$ ve azimut $22.5^\circ$ olur. %95 elipsinin yarı eksenleri $2.448\cdot6.34=15.5$ mm ve $2.448\cdot3.44=8.4$ mm'dir. $f=9$ için (22.23) denklemi $k=\sqrt{9 (0.05^{-2/9}-1)}=2.918$ verir ve yarı eksenler 18.5 mm ile 10.0 mm, yani %19 daha büyük olur. Azimut aynıdır.

**22.6** Beyazlatılmış ölçülerin ağırlıkları eşittir, dolayısıyla (14.14) ve (14.16) geçerlidir. Grupta tek bir uydu (ölçü) $i$ varsa, $\hat s=r_i/M_{ii}$ ile $\mathbf r'=\mathbf r-\mathbf M_{:,i} \hat s$ olur. O zaman:

```math
\lVert\mathbf r'\rVert^2=\lVert\mathbf r\rVert^2-2\hat s\,\mathbf M_{:,i}^\top\mathbf r+\hat s^2\,\mathbf M_{:,i}^\top\mathbf M_{:,i}
=\lVert\mathbf r\rVert^2-2\hat s\,r_i+\hat s^2M_{ii}=\lVert\mathbf r\rVert^2-\frac{r_i^2}{M_{ii}},
```

Burada $\mathbf M_{:,i}^\top\mathbf r=r_i$ ve $\mathbf M_{:,i}^\top\mathbf M_{:,i}=M_{ii}$ kullanılmıştır. Son terim $t_i^2$'dir, çünkü $M_{ii}$, $r_i$'nin varyansıdır.

**22.7** 0 ile 199 arasındaki tohumlarla (seed) yanlış baz 176 durumda bulundu, 3 durumda ise iyi bir baz çıkarıldı. 2 cm'lik yanlış yükseklikle yalnızca 16 kez bulundu. Bu, bulunabilen en küçük hatanın 38 mm olmasıyla uyumludur: 50 mm'lik bir hata çoğu durumda, 20 mm'lik bir hata seyrek bulunur. Hiç hata yokken 200 durumun 4'ünde iyi bir baz çıkarıldı.

**22.8** Artık her oturum C'nin aynı hatasını içerir. Hata AC, BC, DC ve CE bazlarında tutarlıdır. Örnekteki tohum için varyans faktörü 5.1'dir, hiçbir test değeri 2.3'ü aşmaz ve hiçbir şey çıkarılmaz. C'nin yüksekliği, 3.6 mm'lik standart sapmasına karşın 42 mm yanlıştır. Dengelemenin bunu görme olanağı yoktur. Bunu yalnızca antenin yeniden kurulması, yükseklik farkının başka bir yöntemle doğrudan ölçülmesi ya da yüksekliği bilinen bir nokta ortaya çıkarır.

## 23. bölüm

**23.1** Payda $1-0.00266\cos93.8^\circ-0.28\times10^{-6}\cdot980=0.99990$ olduğundan ZHD $=0.0022768\cdot905.3/0.99990=2.0614$ m ve ZWD $=139.6$ mm'dir. $Q=10^6/\bigl(461522 (3739/272+0.221)\bigr)=0.1551$, PWV $=21.7$ mm.

**23.2** Hidrostatik gecikme $2\cdot2.28=4.6$ mm fazla, ıslak gecikme 4.6 mm eksik, su buharı $0.156\cdot4.6=0.7$ mm eksik çıkar.

**23.3** $k_2'$ olmadan: $Q=10^6T_m/(\rho_wR_vk_3)=T_m/(1000\cdot461.522\cdot3739/10^6)=T_m/1725.6$. 273 K'de bu, 0.1557 yerine 0.1582'dir. Yaklaşım %1.6 fazla büyüktür; bu, $k_2'=0.221$'in $k_3/T_m=13.7$'ye oranıdır.

**23.4** $q=40.31\times10^{16} (1/f_{5}^2-1/f_1^2)=0.1288$ m/TECU. 12 ns 3.60 m eder, dolayısıyla $3.60/0.1288=27.9$ TECU. E1'de bu, eğik gecikmelerde $27.9\cdot0.1624=4.5$ m'lik bir kaymadır.

**23.5** $F(80^\circ)=1.0126$ ve $F(25^\circ)=1.7910$. $41.0=1.0126 V+B$ ve $55.0=1.7910 V+B$ denklemleri $V=14.0/0.7783=18.0$ TECU ve $B=22.8$ TECU verir. Alçak uydu 3 TECU fazla görürse $55.0=1.7910 (V+3)+B$, dolayısıyla $V=(14.0-5.37)/0.7783=11.1$ TECU ve $B=29.8$ TECU olur. Zararsız görünen bir gradyan bias'ı 7 TECU değiştirir. Bir uydu çifti kalibrasyon için çok azdır.

**23.6** İkisinde birer çevrim $\lambda_2-\lambda_1=5.39$ cm ya da 0.513 TECU eder. 30 s içinde iki çevrim, $2\cdot0.513/0.5=2.05$ TECU/dk değerinde tek bir ROT demektir. Pencerede on değer varsa ROTI $2.05\sqrt{0.1\cdot0.9}=0.62$ olur; bu, düzensizlikler için kullanılan olağan eşiğin üstündedir. 60 s'de bir çevrim 0.513 TECU/dk, beş değerle $0.513\sqrt{0.2\cdot0.8}=0.21$ verir.

**23.7** Her beş dakikada bir epok ve 20° yükseklik açısı sınırıyla yaklaşık 1500 değer vardır. Yalnızca (23.15) ile: $V=20.9$ ve $B=29.1$ TECU, yani bias'ta 0.9 TECU hata. Gradyan için ek $F\cdot x$ sütunuyla simülasyon tam olarak 20.0, $-0.5$ ve 30.0 değerlerini geri verir, çünkü model artık eksiksizdir. (Birinci çözümün hatası küçüktür, çünkü bir gün içinde pierce point'ler istasyonun iki yanına da düşer; ortalama enlem farkları yalnızca $-0.5°$'dir. Kısa bir oturumda ya da tek yanlı bir gökyüzünde hata daha büyük olur.)

```python
lat, lon = np.radians(47.0), np.radians(8.0)
enu = np.array([[-np.sin(lon), np.cos(lon), 0], [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]])

def directions(t, a=26.56e6, inc=np.radians(55.0)):
    """Unit vectors (east, north, up) to 24 satellites in six orbital planes, as in chapter 16."""
    i, j = np.divmod(np.arange(24), 4)
    node = 2 * np.pi * i / 6 - 7.2921151467e-5 * t
    v = 2 * np.pi * (j / 4 + i / 24) + np.sqrt(3.986004418e14 / a**3) * t
    r = a * np.column_stack([np.cos(node) * np.cos(v) - np.sin(node) * np.sin(v) * np.cos(inc),
                             np.sin(node) * np.cos(v) + np.cos(node) * np.sin(v) * np.cos(inc), np.sin(v) * np.sin(inc)])
    d = r @ enu.T - np.array([0, 0, 6371e3])
    return d / np.linalg.norm(d, axis=1)[:, None]

def F(e):
    return 1 / np.sqrt(1 - (6371 / (6371 + 506.7) * np.sin(0.9782 * (np.pi / 2 - e)))**2)

rows, y = [], []
for t in np.arange(0, 86400, 300):
    u = directions(t)
    u = u[u[:, 2] > np.sin(np.radians(20))]
    e, a = np.arcsin(u[:, 2]), np.arctan2(u[:, 0], u[:, 1])
    psi = np.pi / 2 - e - np.arcsin(6371 / 6821 * np.cos(e))
    x = np.degrees(np.arcsin(np.sin(lat) * np.cos(psi) + np.cos(lat) * np.sin(psi) * np.cos(a)) - lat)
    rows.append(np.column_stack([F(e), np.ones(e.size), F(e) * x]))
    y.append((20 - 0.5 * x) * F(e) + 30)
A, y = np.vstack(rows), np.concatenate(y)
print(np.linalg.lstsq(A[:, :2], y, rcond=None)[0], np.linalg.lstsq(A, y, rcond=None)[0])
```

```text
[20.93852406 29.05524167] [20.  30.  -0.5]
```

**23.8** $12/0.1585=76$ mm zenit gecikmesi, bir saat içinde. $10^{-4}$ m/√s'lik süreç gürültüsü bir saatte 6 mm'ye izin verir, yani bu 13 sigmadır. Filtre değişimi fazla yavaş izler, bir kısmını da yüksekliğe yüklerdi. Böyle bir hava için ıslak gecikmenin gürültüsü üç ile on kat artırılırdı; bunun bedeli, olağan günlerde daha gürültülü bir yükseklik ve daha gürültülü zenit gecikmeleridir. Smoothing uygulanan statik işlemede zarar daha azdır, çünkü konum bütün günün verisiyle kısıtlanır.

## 24. bölüm

**24.1** (24.4)'e göre $C=\sqrt{2.1^2+1.4^2}=2.52$ mm. $\mathrm{atan2}(1.4,-2.1)=2.554$ rad (ikinci bölge: kosinüs eksi, sinüs artı). $2\pi$'ye bölünce 0.406 yıl ya da 148 gün, yani yaklaşık 28 Mayıs.

**24.2** Yılda 52 konumla 3 yıl sonra $N=156$ ve $\sigma_v=\sqrt{12}\cdot5/(3\sqrt{156})=0.46$ mm/yıl; 10 yıl sonra ($N=520$) 0.076 mm/yıl olur. $\sqrt{12}\cdot5/(T\sqrt{52T})$ ifadesinde $\sigma_v=0.1$ istenirse $T^{3/2}=24.0$ ve $T=8.3$ yıl çıkar. Flicker noise için 24.6 kısmındaki tablo 4, 8 ve 16 yılda $5\times(0.260,\ 0.123,\ 0.059)=1.30,\ 0.62,\ 0.30$ mm/yıl verir. $1/T$ ile enterpole edilince: 3 yıl sonra yaklaşık 1.7 mm/yıl, 10 yıl sonra 0.5 mm/yıl. (Doğrudan hesapla: 1.78 ve 0.48.) 0.1 mm/yıl için neredeyse 50 yıl gerekirdi. Basit formül 3 yıl sonra 4 kat, 10 yıl sonra 6 kat yanlıştır: seri ne kadar uzunsa o kadar abartır.

**24.3** (24.10)'dan $C=6$ mm ile: 1 yıl için yılda 11.5 mm, 1.5 yıl için 1.1, 2 yıl için 2.9, 4 yıl için 0.7. En çok iki yıl ölçülebiliyorsa mevsimlik hareket açısından 1.5 yıl 2 yıldan iyidir. (Gürültü açısından uzun seri daha iyidir. Mevsimlik terimler, olması gerektiği gibi, kestirilirse iki yıl yeğlenir.)

**24.4** $N$ çift ve $t_i-\bar t=(i-\frac{N+1}{2})\Delta$ olsun. Atlama ikinci yarıya $g$ ekler. Pay $g\sum_{i>N/2}(t_i-\bar t)$ olur. İkinci yarıda ortalaması $N\Delta/4$ olan $N/2$ değer vardır, dolayısıyla pay $gN^2\Delta/8$'dir. Payda $\Delta^2N(N^2-1)/12\approx\Delta^2N^3/12$'dir. Bölüm, $T=N\Delta$ ile $\frac{12g}{8N\Delta}=1.5g/T$ eder. Bu, $q=\frac12$ için (24.31)'dir.

**24.5** $\kappa=1$ ile (24.17)'den: $h_0=1$, $h_1=\frac12$, $h_2=\frac12\cdot\frac{1.5}{2}=\frac38$. $\mathbf U$'nun $(1,0,0)$, $(\frac12,1,0)$, $(\frac38,\frac12,1)$ satırlarıyla skaler çarpımlar şunlardır:

```math
\mathbf J=\begin{pmatrix}1&0.5&0.375\\0.5&1.25&0.6875\\0.375&0.6875&1.390625\end{pmatrix}
```

Random walk için bütün $h_i=1$'dir. $\mathbf U$'nun $i$. satırı $i$ tane birden ve ardından gelen sıfırlardan oluşur. $i$ ve $j$ satırlarının skaler çarpımı, ikisinde de bir bulunan yerleri sayar; bu da $i$ ile $j$'nin küçük olanıdır. (Sözle: $i$ ve $j$'deki değerler, erken olan epoka kadarki bütün adımları ortak taşır.)

**24.6** (a) $1.5\cdot8/3=4.0$ mm/yıl; bozulan eğimler: $1/(3-1)$, yani %50, bir medyanın kaldırabileceği sınır. (b) $1.5\cdot8/10=1.2$ mm/yıl; bozulan eğimler $1/9$, yani %11. Uzun bir seri iki yöntemde de tek tek atlamalara karşı korur.

**24.7** Olası bir sonuç (rastgele sayılar `default_rng(24)`, seriden 600 hafta önce başlayan gürültü): saçılma 3.9 mm, beyaz gürültüyle bildirilen yılda 0.085 mm, hızların gerçek saçılması yılda 0.54 mm, yani 6 kat. Flicker noise ile 0.51 bildirilir ve 0.52 bulunur. Dört yıl boyunca günlük konumlarla çarpan 9 idi. Burada daha küçüktür, çünkü konum sayısı daha azdır; serinin uzunluğuyla büyürdü, çünkü beyaz gürültü $T^{-3/2}$ vaat eder, flicker noise ise yalnızca yaklaşık $T^{-1}$.

**24.8** `rng = np.random.default_rng(7)` ile, outlier olmadan, 21.9'da $+10$ mm ve 22.9'da $-10$ mm atlamalarla: en küçük kareler 13.26 (temiz seri 12.43), eğimlerin medyanı 12.77 (temiz seri 12.41). (24.31)'e göre iki atlamanın bir doğruya katkısı yılda $\frac{60}{4}(0.475\cdot0.525-0.725\cdot0.275)=+0.75$ mm'dir: birbirlerini neredeyse götürürler, çünkü ikisi de ortaya yakın ve zıt işaretlidir. Medyan için bütün eğimlerin üçte biri yılda 10 mm fazla büyük, üçte biri 10 mm fazla küçüktür ve yalnızca üçte biri iyidir. Medyan yine de iyilerin arasında kalır, çünkü hatalar simetriktir. Ama eğimlerin yayılımı büyüktür ve bildirilen belirsizlik yılda 0.7 mm'den 6.0 mm'ye çıkar. Böylece bir şeylerin yanlış olduğunu dürüstçe söyler. Gürültü modeli olmayan en küçük kareler uydurması bunu söylemezdi.

## 25. bölüm

**25.1** 25.2 kısmındaki örnekten: roll $=\arctan(-0.51/9.79)=-3.0°$, yani sol yan daha aşağıda; pitch $=\arcsin(0.17/9.80)=1.0°$, burun yukarıda. 1 mg'lik hata yerçekiminin binde biridir ve sonucu 0.001 rad, yani 0.06° eğer.

**25.2** Yatay kısım $2\omega_Ev\sin\varphi=2\cdot7.292\cdot10^{-5}\cdot80\cdot\sin41°=7.7\cdot10^{-3}$ m/s² olur ve hareketin sağına, burada doğuya doğrudur. 60 s'de $\frac12\cdot0.0077\cdot60^2=13.8$ m eder.

**25.3** Hızın $s$ anındaki $\delta v$ değişimi, $t$ anındaki konumu $(t-s)\delta v$ kadar kaydırır. Farklı anlardaki değişimler bağımsızdır, bu yüzden varyanslar toplanır:

```math
\sigma_r^2=\int_0^tN_a^2(t-s)^2\,ds=N_a^2\frac{t^3}{3} .
```

Eğimin $s$ anındaki $\delta\theta$ değişimi o andan sonra $g \delta\theta$ ivmesine, $t$ anında da $\frac12g \delta\theta(t-s)^2$ kaymasına yol açar. Buradan

```math
\sigma_r^2=\int_0^tN_g^2\,\frac{g^2(t-s)^4}{4}\,ds=g^2N_g^2\frac{t^5}{20} .
```

**25.4** Kesinti 50 s sürer. Formüller 63 m (consumer), 21 m (industrial), 1.95 m (tactical) ve 0.4 m (navigation) verir: tactical sınıfı ancak yeter. Kesintinin yarısıyla, 25 s ile, 8.6, 2.9, 0.4 ve 0.1 m bulunur. Yumuşatmadan sonra 3 m için industrial sınıfı yeter. Uygulamada sonuç daha da iyidir, çünkü ortada iki sonuç buluşur ve ortalamaları alınır. 25.9 kısmındaki araç kısıtıyla bunu çok daha ucuz sensörler de başarır.

**25.5** (a) Heading yalnız ölçülen özgül kuvveti döndürür. Yatay ivme yoksa döndürülecek bir şey de yoktur; hız uydulardan gelir. (b) Hız 6 m/s azalır. Filtre bu değişimi 1° yanlış yönde hesaplar, böylece hareket yönüne dik $6\cdot\sin1°=0.10$ m/s'lik bir hata oluşur. Bu, Doppler hızının gürültüsünün üç katından fazladır, dolayısıyla görülür.

**25.6** Uydular antenin konumunu doğru verir. Filtre 10 cm kısa bir lever arm çıkardığı için hesaplanan IMU 10 cm fazla ileridedir: kuzeye giderken kuzeye, doğuya giderken doğuya doğru. Araç dönünce yanlış konumun bir yönden ötekine sıçraması gerekirdi, ama ölçülen kuvvetler böyle bir hareket göstermez. Residual'lar heading ile birlikte değişir. Hata gövde eksenlerinde sabit olduğu için, araç döndüğü sürece lever arm'ın üç bileşeni ek durumlar olarak kestirilebilir.

**25.7** Heading satırında `np.radians(80)` yerine `np.radians(0)` yazılınca heading'in standart sapması beş dakika sonunda 7°'ye çıkar, hatası da 7.7°'ye ulaşır. Jiroskop bias'ı bilinmez kalır (saatte 150° yerine 249° bulunur). İvmeölçer bias'ları ise bulunur, çünkü hızı hemen etkilerler. Uydular yokken konum virajlı durumdakinden *daha az* belirsizleşir (60 s sonra 1.10 yerine 0.85 m): döndürülecek bir kuvvet olmadıkça yanlış heading zarar vermez.

**25.8** Her adımda $\mathbf G=\mathbf Q_k\boldsymbol\Phi^\top(\mathbf Q_{k+1}^-)^{-1}$ matrisini, düzeltmeyi (konum yoksa sıfır) ve düzeltilmiş yörüngeyi saklayın. Sonra (25.17) ile geriye doğru gidin. 30 rastgele sayı dizisinde kesintideki en büyük hata filtrede 0.99 m, smoother'da 0.18 m'dir (medyanlar); en kötü dizide 2.3 ve 0.33 m. Smoother'ın en büyük hatası ortaya yakındır, kesintinin başından yaklaşık 35 s sonra. Filtrede 5° yanlış olan baştaki heading, yumuşatmadan sonra 0.1° doğruluktadır.
