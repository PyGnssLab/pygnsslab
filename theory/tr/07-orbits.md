# 7. Uydular nerede

[1. bölümde](01-the-idea.md) uyduların konumlarını bilinen kabul etmiştik. Bu bölüm, bu bilginin nereden geldiğini anlatıyor ve üç soruyu yanıtlıyor: Uydular neden böyle
hareket eder? Alıcı, navigasyon mesajındaki birkaç sayıdan bir uydunun konumunu ve saat hatasını nasıl hesaplar? Birkaç gün sonra çok daha doğru konumları nasıl elde
ederiz? Bunun için [2. bölümü](02-time.md) (zaman ölçekleri, görelilik), [3. bölümü](03-coordinates.md) (Dünya'ya bağlı ve inersiyal çerçeveler, dönme matrisleri) ve
[6. bölümü](06-signals.md) kullanıyoruz.

Simgelerle ilgili bir not: ders kitaplarında eksantrik anomali $E$ ile gösterilir. Bu kitapta $E$ uydunun yükseklik açısıdır; bu yüzden eksantrik anomali için $\mathcal E$ yazıyoruz.

## 7.1 Ne kadar doğru olmalı?

Bir GPS uydusu 3.9 km/s hızla, yani tüfek mermisinden daha hızlı hareket eder. Yörüngesini kusursuz bildiğimizi, ama yanlış bir an kullandığımızı düşünelim. Bir milisaniyelik
hata uyduyu 3.9 m kaydırır. Bu, önümüzdeki iki görev hakkında ilk fikri veriyor: hem yörüngeye *hem de* tam zamana ihtiyacımız var.

Uydu konumundaki bir $\delta\mathbf r$ hatası uzaklığa tümüyle yansımaz. Yalnızca alıcı doğrultusundaki bileşeni önemlidir:

```math
\delta\rho = \mathbf u\cdot\delta\mathbf r ,
\tag{7.1}
```

Burada $\mathbf u$ alıcıdan uyduya yönelen birim vektördür. Bir GPS uydusundan bakıldığında bütün Dünya, yarım tepe açısı 13.9° olan bir koninin içine sığar (7.13 kısmı). Bu
yüzden herhangi bir alıcının doğrultusu, Dünya'nın merkezinin doğrultusuna yakındır. Yarıçap doğrultusundaki bir hata uzaklığa neredeyse tümüyle, buna dik bir hata ise en çok
$\sin 13.9^\circ=0.24$ katsayısıyla girer. Yörüngenin önemli bileşeni radyal bileşendir ve bunun hatası uydu saatinin hatasına doğrudan eklenir.

Birkaç metre doğruluğunda konumlar için yaklaşık bir metre doğruluğunda yörüngeler ve saatler yeter. Bunları uyduların kendisi yayınlar. Santimetreler ve milimetreler için ise
hassas yörüngeler ve saatler gerekir; bunları analiz merkezleri yüzlerce istasyonun verisinden hesaplar.

## 7.2 Tek kuvvet: kütle çekimi

Newton yasası şunu söyler: iki kütle birbirini, iki kütleyle doğru, aralarındaki uzaklığın karesiyle ters orantılı bir kuvvetle çeker. Uydunun ivmesi şöyledir:

```math
\ddot{\mathbf r} = -\frac{GM}{r^3}\,\mathbf r , \qquad r = \lvert\mathbf r\rvert ,
\tag{7.2}
```

Burada $\mathbf r$ Dünya'nın merkezinden uyduya giden vektördür. $-\mathbf r/r$ vektörü Dünya'ya doğru olan yönü, $GM/r^2$ çarpanı ise büyüklüğü verir. $GM$, çekim sabiti ile
Dünya'nın kütlesinin çarpımıdır. Bu çarpım, tek tek $G$ ve $M$'den çok daha iyi bilinir ([Petit ve Luzum, 2010][petit-luzum-2010], 1. bölüm):

```math
GM = 3.986004418\times10^{14}\ \text{m}^3/\text{s}^2 .
```

Uydunun kütlesi formülde geçmez. Hafif uydular da ağır uydular da aynı yolu izler.

(7.2)'nin içinde üç varsayım gizlidir: Dünya bir nokta gibi çeker (ya da homojen kabuklardan oluşan bir küre gibi, ki ikisi eşdeğerdir), başka kuvvet yoktur ve koordinat sisteminin
eksenleri dönmez. İlk ikisine 7.6 kısmında döneceğiz. Üçüncüsü, bu kısmın *inersiyal* bir çerçevede geçtiği anlamına gelir (3. bölüm).

GPS yüksekliğinde, $r$ = 26 560 km için, ivme 0.565 m/s²'dir; bu, yeryüzündekinin on yedide biridir. Uydu neden aşağı düşmez? Aslında düşer, hem de sürekli; ama aynı zamanda yana
doğru o kadar hızlı gider ki yeryüzü altında kıvrılıp uzaklaşır. Dairesel bir yörüngede çekim ivmesi, merkezcil ivme $v^2/r$'ye eşit olmalıdır. Buradan hız bulunur:

```math
\frac{v^2}{r} = \frac{GM}{r^2} \quad\Rightarrow\quad v = \sqrt{\frac{GM}{r}} = 3874\ \text{m/s} .
```

## 7.3 Yörünge bir elipstir

### Sabit kalanlar

(7.2) bir diferansiyel denklemdir. Bilgisayarla adım adım çözebiliriz (ileride bunu da yapacağız). Ama iki büyüklük zamanla değişmez ve bunlar bize hiç integrasyon yapmadan
yörüngenin biçimini verir ([Montenbruck ve Gill, 2000][montenbruck-gill-2000], 2. bölüm).

**Açısal momentum** (birim kütle başına) $\mathbf h = \mathbf r\times\dot{\mathbf r}$'dir. Türevi şöyledir:

```math
\dot{\mathbf h} = \dot{\mathbf r}\times\dot{\mathbf r} + \mathbf r\times\ddot{\mathbf r} = \mathbf 0 - \frac{GM}{r^3}\,\mathbf r\times\mathbf r = \mathbf 0 ,
\tag{7.3}
```

Burada, bir vektörün kendisiyle vektörel çarpımının sıfır olduğunu kullandık. Demek ki $\mathbf h$'nin büyüklüğü de yönü de sabittir. $\mathbf r$ ve $\dot{\mathbf r}$ ona diktir. **Uydu, Dünya'nın
merkezinden geçen sabit bir düzlemde kalır**; buna *yörünge düzlemi* denir.

Sabit kalan ikinci büyüklük olan **dışmerkezlik vektörü** o kadar kolay göze çarpmaz:

```math
\mathbf e = \frac{\dot{\mathbf r}\times\mathbf h}{GM} - \frac{\mathbf r}{r} .
\tag{7.4}
```

Bunun sabit olduğunu gösterelim. $\mathbf a\times(\mathbf b\times\mathbf c) = \mathbf b(\mathbf a\cdot\mathbf c) - \mathbf c(\mathbf a\cdot\mathbf b)$ kuralıyla birinci parçanın türevi şöyle olur:

```math
\frac{\ddot{\mathbf r}\times\mathbf h}{GM} = -\frac{1}{r^3}\,\mathbf r\times(\mathbf r\times\dot{\mathbf r})
= -\frac{1}{r^3}\big[\mathbf r(\mathbf r\cdot\dot{\mathbf r}) - \dot{\mathbf r}\,r^2\big]
= \frac{\dot{\mathbf r}}{r} - \frac{\mathbf r\,(\mathbf r\cdot\dot{\mathbf r})}{r^3} .
```

İkinci parçanın, yani $\mathbf r/r$'nin türevi bölüm kuralına göre $\dot{\mathbf r}/r - \mathbf r \dot r/r^2$'dir. $r^2 = \mathbf r\cdot\mathbf r$ eşitliğinden
$r\dot r = \mathbf r\cdot\dot{\mathbf r}$ çıkar. Demek ki iki parçanın türevi eşittir ve $\dot{\mathbf e} = \mathbf 0$ olur. $\mathbf e$ vektörü yörünge düzleminin içindedir (iki parçası
da $\mathbf h$'ye diktir) ve hep aynı yönü gösterir.

### Biçim

Şimdi (7.4)'ü $\mathbf r$ ile skaler çarpalım. $\nu$, $\mathbf r$ ile $\mathbf e$ arasındaki açı ve $e = \lvert\mathbf e\rvert$ olsun. Sol tarafta $r e\cos\nu$ vardır. Sağ tarafta
$\mathbf r\cdot(\dot{\mathbf r}\times\mathbf h) = (\mathbf r\times\dot{\mathbf r})\cdot\mathbf h = h^2$ olur; burada $h=\lvert\mathbf h\rvert$'dir. Sonuç:

```math
r e\cos\nu = \frac{h^2}{GM} - r \quad\Rightarrow\quad
r = \frac{p}{1+e\cos\nu}, \qquad p = \frac{h^2}{GM} .
\tag{7.5}
```

Bu, kutupsal koordinatlarda, bir odağı başlangıç noktasında duran bir konik kesitin denklemidir. $0\le e<1$ için bir **elipstir**. Dünya bu elipsin merkezinde değil, bir *odağındadır*. Bu,
**Kepler'in birinci yasasıdır**.

Bunun bir elips olduğunu görmek için düzlemde $x=r\cos\nu$ ($\mathbf e$ boyunca) ve $y=r\sin\nu$ koordinatlarını kullanalım. (7.5) o zaman $r = p - e x$ olur. Karesini alalım:
$x^2+y^2 = (p-ex)^2$. Kareye tamamlayınca şu elde edilir:

```math
\frac{(x+ae)^2}{a^2} + \frac{y^2}{b^2} = 1, \qquad a = \frac{p}{1-e^2}, \qquad b = a\sqrt{1-e^2} .
\tag{7.6}
```

$a$ **büyük yarı eksen**, $b$ küçük yarı eksen, $e$ ise **dışmerkezliktir** (eccentricity). Elipsin merkezi $x=-ae$ noktasındadır. Uydu Dünya'ya en yakın konumuna $\nu=0$'da, yani
**yerberide** (perigee) gelir; burada $r=a(1-e)$ olur. En uzak konumu $\nu=180^\circ$'de, yani *yerötededir* (apogee); burada $r=a(1+e)$ olur. $\mathbf e$ vektörü yerberiyi gösterir. $\nu$ açısına
**gerçek anomali** (true anomaly) denir.

Navigasyon uydularının yörüngeleri neredeyse daireseldir. $e$ = 0.01 ve $a$ = 26 560 km için uzaklık ±266 km değişir. Elipsin kendisi ise daireden yalnızca $a-b = a e^2/2$ = 1.3 km
kadar ayrılır.

### Ne kadar hızlı

Kısa bir $dt$ süresinde yarıçap vektörü, alanı $\tfrac12\lvert\mathbf r\times\dot{\mathbf r} dt\rvert = \tfrac12 h dt$ olan bir üçgeni tarar. $h$ sabit olduğundan **eşit sürelerde eşit
alanlar taranır** (Kepler'in ikinci yasası). Uydu yerberi yakınında daha hızlıdır.

$T_{\text{rev}}$ süren bir dolanımda alanın tümü, yani $\pi a b$ taranır: $\tfrac12 h T_{\text{rev}} = \pi a b$. $h = \sqrt{GM p} = \sqrt{GM a(1-e^2)}$ ve (7.6)'daki $b$ yerine konunca
$\sqrt{1-e^2}$ çarpanı sadeleşir ve **Kepler'in üçüncü yasasını** elde ederiz:

```math
T_{\text{rev}} = 2\pi\sqrt{\frac{a^3}{GM}}, \qquad n = \frac{2\pi}{T_{\text{rev}}} = \sqrt{\frac{GM}{a^3}} .
\tag{7.7}
```

$n$ ortalama açısal hızdır; buna **ortalama hareket** (mean motion) denir. Periyot yalnızca büyük yarı eksene bağlıdır. GPS için 43 077 s, yani 11 h 58 min'dir.

İşe yarayan son bir formül daha var. Birim kütle başına enerji, $\tfrac12v^2-GM/r$, sabittir; bu, türevi alınıp (7.2) kullanılarak doğrulanabilir. Yerberide $r = a(1-e)$ ve
$v = h/r$'dir. $h^2 = GM a(1-e^2)$ yerine konunca bu sabit $-GM/2a$ çıkar. Dolayısıyla:

```math
v^2 = GM\Big(\frac2r-\frac1a\Big) .
\tag{7.8}
```

## 7.4 Elips üzerindeki konum: Kepler denklemi

Yörüngenin biçimini ve bir dolanımın süresini biliyoruz. Bize gereken, verilen bir andaki konumdur. Dairede bu kolay olurdu: açı düzgün artar. Elipste ise $\nu$ açısı düzgün
artmaz. Kepler sorunu yardımcı bir açıyla çözdü.

![Yardımcı çemberiyle elips, gerçek ve eksantrik anomali](figures/ch07-ellipse.svg)

*Dışmerkezliği 0.5 olan yörünge (mavi; gerçekte dışmerkezlik çok daha küçüktür) ve yarıçapı $a$ olan çember. Eksantrik anomali $\mathcal E$, çemberin merkezinde, uydunun dik olarak tam üstüne düşen
çember noktasına kadar ölçülen açıdır. Gerçek anomali $\nu$ Dünya'daki açıdır. Ortalama anomali $M$ (noktalı) zamanla düzgün artar.*

Elipsin merkezi çevresine $a$ yarıçaplı bir çember çizelim ve uyduyu dik olarak bu çemberin üzerine taşıyalım. Merkezdeki açı **eksantrik anomalidir** (eccentric anomaly), $\mathcal E$. Elips, bir yönde $b/a$
çarpanıyla sıkıştırılmış bir çemberdir. Bu yüzden, odaktan ölçülen koordinatlar şöyledir:

```math
x = a(\cos\mathcal E - e), \qquad y = b\sin\mathcal E = a\sqrt{1-e^2}\,\sin\mathcal E ,
\tag{7.9}
```

Dünya'dan uzaklık $\sqrt{x^2+y^2}$'dir. Bu karekök tam olarak alınabilir ve şu çıkar:

```math
r = a(1-e\cos\mathcal E) ,
\tag{7.10}
```

Gerçek anomali ise $\tan\nu = y/x$'ten bulunur:

```math
\nu = \mathrm{atan2}\big(\sqrt{1-e^2}\,\sin\mathcal E,\ \cos\mathcal E-e\big) .
\tag{7.11}
```

Şimdi zamanla ilişkiye gelelim. Açısal momentum düzlemdeki koordinatlarla $h = x\dot y - y\dot x$ biçimindedir. (7.9) ile şu elde edilir:

```math
h = a(\cos\mathcal E-e)\,b\cos\mathcal E\,\dot{\mathcal E} + b\sin\mathcal E\,a\sin\mathcal E\,\dot{\mathcal E} = ab\,(1-e\cos\mathcal E)\,\dot{\mathcal E} .
```

Öte yandan $h = 2\pi ab/T_{\text{rev}} = n ab$'dir. O halde $(1-e\cos\mathcal E) \dot{\mathcal E} = n$ olur. Bunu yerberi geçişi $t_p$'den beri geçen süre üzerinde integre edersek **Kepler denklemini** buluruz:

```math
\mathcal E - e\sin\mathcal E = M, \qquad M = n\,(t-t_p) .
\tag{7.12}
```

**Ortalama anomali** (mean anomaly) $M$, zamanla düzgün artan bir açıdır. Doğrudan geometrik bir anlamı yoktur. Zamandan konuma giden yol demek ki şudur: $t \to M \to \mathcal E \to (x,y)$.

(7.12), $\mathcal E$ için elemanter fonksiyonlarla çözülemez. Ama iterasyonla çabucak çözülür. **Basit iterasyon** $\mathcal E_0 = M$ ile başlar ve $\mathcal E_{k+1} = M + e\sin\mathcal E_k$ işlemini
yineler. Hata her adımda $e\lvert\cos\mathcal E\rvert$ çarpanıyla küçülür, çünkü sağ tarafın türevi budur. $e$ = 0.01 için adım başına iki basamak kazanırız. **Newton yöntemi**
([ek A](appendix-a-mathematics.md)) $f(\mathcal E)=\mathcal E-e\sin\mathcal E-M$ fonksiyonunun sıfırını arar ve daha hızlıdır:

```math
\mathcal E_{k+1} = \mathcal E_k - \frac{\mathcal E_k-e\sin\mathcal E_k-M}{1-e\cos\mathcal E_k} .
\tag{7.13}
```

```python
import numpy as np

def kepler(M, e, steps=10):
    """Eccentric anomaly from the mean anomaly with Newton's method."""
    ecc = M + e * np.sin(M)
    for _ in range(steps):
        ecc = ecc - (ecc - e * np.sin(ecc) - M) / (1 - e * np.cos(ecc))
    return ecc

M, e, a = 1.0, 0.01, 26560e3
exact = kepler(M, e)
simple, newton = M, M
print("step   error of simple iteration   of Newton  [m along the orbit]")
for k in range(1, 5):
    simple = M + e * np.sin(simple)
    newton = newton - (newton - e * np.sin(newton) - M) / (1 - e * np.cos(newton))
    print(f"{k:3d} {abs(simple - exact) * a:20.6f} {abs(newton - exact) * a:20.6f}")
```

```text
step   error of simple iteration   of Newton  [m along the orbit]
  1          1206.050708             8.056122
  2             6.430461             0.000000
  3             0.034285             0.000000
  4             0.000183             0.000000
```

Newton yöntemiyle navigasyon uyduları için iki adım yeter.

Düzlemdeki **hız**, (7.9)'un türevidir; yukarıda bulduğumuz $\dot{\mathcal E} = n/(1-e\cos\mathcal E)$ ile şöyle olur:

```math
\dot x = -\frac{n a\sin\mathcal E}{1-e\cos\mathcal E}, \qquad \dot y = \frac{n a\sqrt{1-e^2}\,\cos\mathcal E}{1-e\cos\mathcal E} .
\tag{7.14}
```

## 7.5 Yörüngenin uzaydaki durumu

İki sayı ($a$, $e$) elipsin büyüklüğünü ve biçimini, bir sayı ($M$'nin verilen bir andaki değeri) uydunun elips üzerindeki yerini belirler. Elipsi uzaya yerleştirmek için üç sayı daha
gerekir ve bunların üçü de açıdır. Hepsine birlikte altı **Kepler elemanı** denir. Altı olması rastlantı değildir: bir hareket, tek bir andaki üç koordinat ve üç hız
bileşeniyle belirlenir ve bunlar da altı sayıdır.

![Yörünge düzleminin ekvatora göre durumu; eğim, düğüm ve yerberi argümanı](figures/ch07-elements.svg)

*Yörünge düzleminin yönelimi. Çıkış düğümünün rektasensiyonu $\Omega$, düğümü ekvator düzleminde döndürür, eğim $i$ yörünge düzlemini yatırır, yerberi argümanı $\omega_p$ elipsi kendi düzleminde
döndürür. Enlem argümanı $\omega_p+\nu$ toplamıdır.*

* **Eğim** (inclination) $i$, yörünge düzlemi ile ekvator arasındaki açıdır.
* Yörünge ekvatoru iki noktada keser; bunlara *düğüm* (node) denir. Uydu **çıkış düğümünde** (ascending node) güneyden kuzeye geçer. **Çıkış düğümünün rektasensiyonu** $\Omega$, ekvatorda, inersiyal çerçevenin ilkbahar noktasını gösteren $x$ ekseninden bu düğüme kadar olan açıdır.
* **Yerberi argümanı** (argument of perigee) $\omega_p$, yörünge düzleminde çıkış düğümünden yerberiye kadar olan açıdır. (Alışılmış simgesi $\omega$'dır, ama bu kitapta onun başka bir anlamı var.)

Düzlemdeki $(x,y,0)$ koordinatlarından uzaya geçmek için bu üç dönmeyi sırayla geri alırız. 3. bölümdeki $\mathbf R_1$ ve $\mathbf R_3$ dönme matrisleriyle:

```math
\mathbf r = \mathbf R_3(-\Omega)\,\mathbf R_1(-i)\,\mathbf R_3(-\omega_p)\begin{pmatrix}x\\y\\0\end{pmatrix} .
\tag{7.15}
```

Son dönmeyi gerçek anomaliyle birleştirmek kullanışlıdır. Uydu, düğümden $\Phi = \omega_p+\nu$ açısı kadar ileridedir; bu açıya **enlem argümanı** (argument of latitude) denir. (7.15) açık yazılınca şu elde edilir:

```math
\mathbf r = r\begin{pmatrix}\cos\Phi\cos\Omega - \sin\Phi\cos i\sin\Omega\\ \cos\Phi\sin\Omega+\sin\Phi\cos i\cos\Omega\\ \sin\Phi\sin i\end{pmatrix} .
\tag{7.16}
```

Son satırı denetlemek kolaydır: düğümde $\Phi=0$ ve $z=0$'dır; çeyrek dolanım sonra $z=r\sin i$ olur. Bir uydunun enlemi hiçbir zaman yörünge eğimini aşmaz.

**Dünya'ya bağlı koordinatlar.** Dünya yörüngenin altında $\omega_e = 7.292115\times10^{-5}$ rad/s hızla döner. Dünya'ya bağlı $x$ ekseni (Greenwich), inersiyal eksenle yıldız zamanı olan $\theta(t)$ açısını yapar.
Dünya'ya bağlı çerçevede yalnızca $\Omega$ yerine $\Omega-\theta(t)$ koymamız gerekir, çünkü Greenwich meridyeni ile düğüm arasındaki açı budur: *çıkış düğümünün boylamı*.

Dünya'ya bağlı hız, inersiyal hızın yalnızca döndürülmüş hali değildir. Dünya'ya bağlı çerçevede duran bir nokta uzayda $\boldsymbol\omega_e\times\mathbf r$ hızıyla hareket eder. Bu yüzden:

```math
\dot{\mathbf r}_{\text{inersiyal, döndürülmüş}} = \dot{\mathbf r}_{\text{Dünya'ya bağlı}} + \boldsymbol\omega_e\times\mathbf r, \qquad
\boldsymbol\omega_e\times\mathbf r = \omega_e\begin{pmatrix}-y\\x\\0\end{pmatrix} .
\tag{7.17}
```

Bir GPS uydusu için bu fark 1.9 km/s'ye ulaşır. (7.17) bu bölümde bize iki kez gerekecek.

## 7.6 Gerçek yörünge: pertürbasyonlar

(7.2) gerçeğin tamamı olsaydı, altı sayı yörüngeyi sonsuza kadar anlatırdı. Gerçekte başka kuvvetler de vardır. Bunlar 0.565 m/s²'lik ana
terime göre küçüktür, ama hiç durmadan etki eder ([Montenbruck ve Gill, 2000][montenbruck-gill-2000], 3. bölüm).

| neden | GPS yüksekliğindeki ivme [m/s²] | açıklama |
|---|---|---|
| Dünya'nın nokta kütle olarak çekimi | 0.57 | denklem (7.2) |
| Dünya'nın basıklığı ($J_2$) | $5\times10^{-5}$ | aşağıda |
| Ay | $5\times10^{-6}$ | uydunun ve Dünya'nın çekilme ivmeleri arasındaki fark |
| Güneş | $2\times10^{-6}$ | |
| çekim alanının daha ince yapısı | birkaç $10^{-7}$ | |
| güneş ışığının ışınım basıncı | $10^{-7}$ | modellenmesi zor: uydunun biçimine, malzemelerine ve yönelimine bağlı |
| gelgitler, görelilik, Dünya'nın ışınımı | $10^{-9}$ ile $10^{-10}$ arası | |

Bu yükseklikte atmosferin etkisi yok denecek kadar azdır. Hassas yörüngelerde belirsiz kalan, en başta ışık basıncıdır. Bir tonluk bir uyduda bu kuvvet iri bir kum tanesinin ağırlığı
kadardır, yine de uyduyu günde metrelerce kaydırır.

### Dünya'nın basıklığı

Dünya bir elipsoittir. Ekvator çevresindeki fazla kütle uyduyu ekvator düzlemine doğru çeker. Dünya'nın potansiyeli (gradyanı ivmeyi verir) bu yaklaşıklıkla şöyledir:

```math
V = \frac{GM}{r}\Big[1 - J_2\Big(\frac{a_e}{r}\Big)^2\,\frac{3\sin^2\varphi'-1}{2}\Big], \qquad \sin\varphi' = \frac zr ,
\tag{7.18}
```

Burada $J_2 = 1.0826\times10^{-3}$, $a_e$ ekvator yarıçapı ve $\varphi'$ yer merkezli enlemdir ([Petit ve Luzum, 2010][petit-luzum-2010], 1. bölüm). (Bunun kaynağı şudur: her çekim alanı küresel harmonikler
serisine açılabilir; bu, serinin ilk ve açık farkla en büyük terimidir. Seriyi burada türetmiyoruz.) Bize gradyan gerekiyor. İkinci parça $z$ ile yazılınca
$-\tfrac12 GM J_2a_e^2 (3z^2r^{-5} - r^{-3})$ olur. $\partial r/\partial x = x/r$ ile şunu buluruz:

```math
\begin{aligned}
\ddot x &= -\frac{GM}{r^3}x - \frac32\,\frac{GM J_2 a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)x , \\
\ddot y &= -\frac{GM}{r^3}y - \frac32\,\frac{GM J_2 a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)y , \\
\ddot z &= -\frac{GM}{r^3}z - \frac32\,\frac{GM J_2 a_e^2}{r^5}\Big(3-\frac{5z^2}{r^2}\Big)z .
\end{aligned}
\tag{7.19}
```

Bu, yörüngeye ne yapar? En belirgin etki düğümdedir. Ek kuvvetin Dünya'nın merkezine yönelmeyen bileşeni $z$ ekseni doğrultusunda $-3GMJ_2a_e^2 z/r^5$'tir: uyduyu ekvatora çeker. Bu kuvvet,
yörüngeyi ekvatora yatırmak isteyen bir tork doğurur. Ama yörünge dönen bir topaç gibi davranır: yatmaz, yana döner. Hesap, dairesel yörünge için kısadır. Düğümü $x$ eksenine koyalım; o zaman
$\mathbf r = r(\cos\Phi, \sin\Phi\cos i, \sin\Phi\sin i)$ olur. Tork şöyledir:

```math
\dot{\mathbf h} = \mathbf r\times\Big(0,\,0,\,-3GMJ_2a_e^2\frac{z}{r^5}\Big)
= -\frac{3GMJ_2a_e^2}{r^3}\,\sin\Phi\sin i\begin{pmatrix}\sin\Phi\cos i\\-\cos\Phi\\0\end{pmatrix} .
```

Bir dolanım üzerinden ortalama alınınca $\sin^2\Phi$ yerine $\tfrac12$, $\sin\Phi\cos\Phi$ yerine 0 gelir. Ortalama tork $x$ yönünde $-\tfrac32GMJ_2a_e^2r^{-3}\sin i\cos i$'dir. Açısal momentum
$\mathbf h = h(\sin\Omega\sin i, -\cos\Omega\sin i, \cos i)$ biçimindedir ve $\Omega=0$'da düğümün dönmesi onun $x$ bileşenini $h\sin i \dot\Omega$ hızıyla değiştirir. İkisini eşitleyip $h = n r^2$ ve
$GM = n^2r^3$ kullanınca:

```math
\dot\Omega = -\frac32\,J_2\Big(\frac{a_e}{a}\Big)^2 n\cos i .
\tag{7.20}
```

Bir GPS uydusunun yörünge düzlemi günde 0.039°, yılda 14° batıya döner. Yörünge üzerinde bu, günde 18 km eder. Bu sayıyla navigasyon mesajında yeniden karşılaşacağız.

### Sayısal integrasyon

Birden çok kuvvet olunca artık kapalı bir formül yoktur. Hareket denklemlerini adım adım integre ederiz. Konumu ve hızı tek bir $\mathbf s = (\mathbf r,\dot{\mathbf r})$ vektöründe toplayalım. Bunun
türevi $\dot{\mathbf s} = \mathbf f(\mathbf s) = (\dot{\mathbf r},\ddot{\mathbf r})$ bilinir: hız vektörün içindedir, ivme de konumdan çıkar.

En basit yöntem, $\Delta t$ adımını adımın başındaki türevle atar (Euler). Kötü bir yöntemdir, çünkü türev adım boyunca değişir. Klasik **Runge-Kutta yöntemi**
([Montenbruck ve Gill, 2000][montenbruck-gill-2000], 4. bölüm) türevi dört kez hesaplar, bir kez başta, iki kez ortada, bir kez sonda:

```math
\begin{aligned}
\mathbf k_1 &= \mathbf f(\mathbf s), &
\mathbf k_2 &= \mathbf f(\mathbf s+\tfrac{\Delta t}2\mathbf k_1), &
\mathbf k_3 &= \mathbf f(\mathbf s+\tfrac{\Delta t}2\mathbf k_2), &
\mathbf k_4 &= \mathbf f(\mathbf s+\Delta t\,\mathbf k_3), \\
&& \mathbf s(t+\Delta t) &= \mathbf s + \frac{\Delta t}{6}(\mathbf k_1+2\mathbf k_2+2\mathbf k_3+\mathbf k_4) . &&
\end{aligned}
\tag{7.21}
```

$\mathbf f$ yalnızca zamana bağlı olsaydı bu, integraller için Simpson kuralı olurdu. Ağırlıklar, sonuç kesin çözümün Taylor serisiyle $\Delta t^4$ terimine kadar uyuşacak biçimde seçilmiştir. (Kanıtı uzun
bir katsayı karşılaştırmasıdır; burada vermiyoruz.) Bir adımın hatası $\Delta t^5$ ile orantılıdır. Adım sayısı $1/\Delta t$ ile orantılı olduğundan, belirli bir süre sonundaki hata $\Delta t^4$ ile orantılı
olur: adım yarıya inince hata on altıda birine iner.

Örnek program bir yörüngeyi her seferinde tek bir pertürbasyonla on iki saat boyunca integre ediyor ve uydunun, pertürbasyonsuz yörüngeden ne kadar uzağa vardığını gösteriyor:

```python
GM, J2, AE = 3.986004418e14, 1.0826257e-3, 6378137.0
MOON, SUN = 4.9028e12, 1.32712e20

def rk4(f, s, t_total, steps):
    h = t_total / steps
    for _ in range(steps):
        k1 = f(s); k2 = f(s + h / 2 * k1); k3 = f(s + h / 2 * k2); k4 = f(s + h * k3)
        s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return s

def third_body(r, gm, d):                         # attraction of the satellite minus that of the Earth
    return gm * ((d - r) / np.linalg.norm(d - r) ** 3 - d / np.linalg.norm(d) ** 3)

def flattening(r):
    q, z2 = -1.5 * GM * J2 * AE ** 2 / np.linalg.norm(r) ** 5, 5 * r[2] ** 2 / (r @ r)
    return q * r * np.array([1 - z2, 1 - z2, 3 - z2])

def motion(extra):
    return lambda s: np.concatenate([s[3:], -GM * s[:3] / np.linalg.norm(s[:3]) ** 3 + extra(s[:3])])

forces = {"flattening": flattening,
          "Moon": lambda r: third_body(r, MOON, np.array([3.844e8, 0.0, 0.0])),
          "Sun": lambda r: third_body(r, SUN, np.array([0.0, 1.496e11, 0.0])),
          "sunlight": lambda r: np.array([0.0, -1e-7, 0.0])}
inc = np.radians(55.0)
start = np.concatenate([[a, 0, 0], np.sqrt(GM / a) * np.array([0, np.cos(inc), np.sin(inc)])])
print("distance from the undisturbed orbit [m]   after 1 h      6 h       12 h")
for name, force in forces.items():
    d = [np.linalg.norm((rk4(motion(force), start, h * 3600, h * 60) - rk4(motion(lambda r: 0 * r), start, h * 3600, h * 60))[:3]) for h in (1, 6, 12)]
    print(f"{name:32s} {d[0]:15.1f} {d[1]:10.0f} {d[2]:10.0f}")
```

```text
distance from the undisturbed orbit [m]   after 1 h      6 h       12 h
flattening                                 332.0       9060      17175
Moon                                        33.5        653       1080
Sun                                          7.1        121        235
sunlight                                     0.6         31         25
```

Saatler içinde bu kuvvetler uyduyu yüzlerce metre, hatta kilometrelerce kaydırır. Bunu hiçbir sabit elips anlatamaz. İki çıkış yolu vardır ve sistemler ikisini de kullanır: GPS, Galileo ve BeiDou,
birkaç saat geçerli olan, düzeltmeli bir elips yayınlar (sonraki kısım). GLONASS ise bir an için konumu ve hızı yayınlar, integrasyonu kullanıcıya bırakır (7.8 kısmı).

## 7.7 Yayın efemerisi

### Düşünce

Her sistemin kontrol bölümü uydularını izler, yörüngelerini belirler ve bunları ileriye doğru öngörür. Sonra öngörünün birkaç saatlik parçasına hafifçe değiştirilmiş bir Kepler yörüngesi uydurur. Parametreler uyduya yüklenir, uydu da
bunları yayınlar. Yeni bir takım GPS'te iki saatte bir, BeiDou'da her saat, Galileo'da daha da sık gelir ([IS-GPS-200][is-gps-200]; [BeiDou ICD][beidou-icd]).

Bu değiştirilmiş yörüngenin 16 parametresi vardır:

| simge | anlamı | örnek (G05) |
|---|---|---|
| $t_{oe}$ | efemerisin referans zamanı, hafta saniyesi | 172 800 |
| $\sqrt a$ | büyük yarı eksenin karekökü [$\mathrm{m}^{1/2}$] | 5153.588 |
| $e$ | dışmerkezlik | 0.0057448 |
| $i_0$ | $t_{oe}$ anındaki eğim [rad] | 0.970661 |
| $\Omega_0$ | düğümün boylamı, bkz. (7.27) [rad] | $-2.385419$ |
| $\omega_p$ | yerberi argümanı [rad] | 1.233505 |
| $M_0$ | $t_{oe}$ anındaki ortalama anomali [rad] | 0.0352219 |
| $\Delta n$ | ortalama hareketin düzeltmesi [rad/s] | $4.48\times10^{-9}$ |
| $\dot\Omega$ | düğümün değişim hızı [rad/s] | $-8.106\times10^{-9}$ |
| $\dot i$ (IDOT) | eğimin değişim hızı [rad/s] | $5.94\times10^{-10}$ |
| $C_{us}, C_{uc}$ | enlem argümanının düzeltmeleri [rad] | $9.88\times10^{-6}$, $3.66\times10^{-6}$ |
| $C_{rs}, C_{rc}$ | yarıçapın düzeltmeleri [m] | 66.0, 193.9 |
| $C_{is}, C_{ic}$ | eğimin düzeltmeleri [rad] | $8.38\times10^{-8}$, $-7.08\times10^{-8}$ |

Bunların altısı, referans zamanındaki Kepler elemanlarıdır. Üç değişim hızı elemanların zamanla kaymasını sağlar: $\dot\Omega$ büyük ölçüde basıklığın (7.20) etkisidir. Formülümüz bu yörünge için
$-7.7\times10^{-9}$ rad/s veriyor, mesajda ise $-8.1\times10^{-9}$ var. (Geri kalanı Ay'dan ve Güneş'ten gelir.)

Peki $C$ harfli altı sayı niçin var? Basıklık, yörüngenin kuzey ve güney yarısında aynı biçimde etki eder. Bu yüzden etkisi her dolanımda *iki kez* yinelenir. Düzeltmelerin, enlem argümanının iki katıyla
$C_s\sin2\Phi+C_c\cos2\Phi$ biçiminde olması bundandır. Büyüklükleri: yarıçapta $C_{rc}$ = 194 m, yörünge boyunca $a C_{us}$ = 262 m.

### Algoritma

GPS haftasının saniyesi olarak verilen $t$ anındaki konum için adımlar şunlardır ([IS-GPS-200][is-gps-200]). Çoğunu yukarıda türettik.

1. Büyük yarı eksen, ortalama hareket ve referans epokundan beri geçen süre:

```math
a = (\sqrt a)^2, \qquad n = \sqrt{\frac{GM}{a^3}} + \Delta n, \qquad t_k = t - t_{oe} .
\tag{7.22}
```

$t_k$'nin mutlak değeri yarım haftayı, yani 302 400 s'yi aşmamalıdır. $t_k$ bundan büyükse bir hafta (604 800 s) çıkarın; negatif sınırın altındaysa bir hafta ekleyin. Yoksa hafta değişimi bir haftalık bir hataya yol açar.

2. Ortalama, eksantrik ve gerçek anomali:

```math
M_k = M_0+n\,t_k, \qquad \mathcal E_k - e\sin\mathcal E_k = M_k, \qquad \nu_k = \mathrm{atan2}(\sqrt{1-e^2}\sin\mathcal E_k,\ \cos\mathcal E_k-e) .
\tag{7.23}
```

3. Düzeltmesiz enlem argümanı $\Phi_k = \nu_k+\omega_p$ ve düzeltmeler:

```math
\begin{aligned}
\delta u_k &= C_{us}\sin2\Phi_k + C_{uc}\cos2\Phi_k, \\
\delta r_k &= C_{rs}\sin2\Phi_k + C_{rc}\cos2\Phi_k, \\
\delta i_k &= C_{is}\sin2\Phi_k + C_{ic}\cos2\Phi_k .
\end{aligned}
\tag{7.24}
```

4. Düzeltilmiş enlem argümanı, yarıçap ve eğim:

```math
u_k = \Phi_k+\delta u_k, \qquad r_k = a(1-e\cos\mathcal E_k)+\delta r_k, \qquad i_k = i_0+\dot i\,t_k+\delta i_k .
\tag{7.25}
```

5. Yörünge düzlemindeki konum; ilk eksen düğüme yönelir:

```math
x'_k = r_k\cos u_k, \qquad y'_k = r_k\sin u_k .
\tag{7.26}
```

6. $t$ anında çıkış düğümünün boylamı:

```math
\Omega_k = \Omega_0 + (\dot\Omega-\omega_e)\,t_k - \omega_e\,t_{oe} .
\tag{7.27}
```

Bu satır açıklama ister. $\Omega_0$, $t_{oe}$ anındaki düğüm ile *haftanın başındaki* Greenwich meridyeni arasındaki açıdır. Greenwich $t_{oe}$'ye kadar $\omega_et_{oe}$, oradan $t$'ye kadar da
$\omega_et_k$ kadar daha dönmüştür. Bu arada düğümün kendisi $\dot\Omega t_k$ kadar ilerlemiştir. Bu yüzden yıldız zamanına gerek kalmaz.

7. Dünya'ya bağlı koordinatlar, yani $\Omega_k$ ile (7.16) denklemi:

```math
\begin{aligned}
x &= x'_k\cos\Omega_k - y'_k\cos i_k\sin\Omega_k, \\
y &= x'_k\sin\Omega_k + y'_k\cos i_k\cos\Omega_k, \\
z &= y'_k\sin i_k .
\end{aligned}
\tag{7.28}
```

Sonuç, *$t$ anının* Dünya'ya bağlı çerçevesindedir. Bu, 7.11 kısmında önem kazanacak. Bulunan, uydunun kütle merkezinin değil *anteninin* konumudur.

Sabitler algoritmanın parçasıdır. GPS $GM = 3.986005\times10^{14}$ m³/s² ve $\omega_e = 7.2921151467\times10^{-5}$ rad/s değerlerini şart koşar. Birincisi bilinen en iyi değer değildir, ama parametreler onunla
uydurulmuştur. "Daha iyi" bir değer kullanan, daha kötü bir konum hesaplar (alıştırma 7.4).

### Çözümlü örnek

Aşağıdaki, 9 Nisan 2024 tarihli bir RINEX navigasyon dosyasından bir kayıttır. İlk satırda uydu, saatin referans zamanı ve üç saat katsayısı bulunur. Öteki satırların sayıları mesajdaki sırayla gelir. (`E` harfi üssü ayırır.
Mesajın kendisinde açılar yarım daire biriminde verilir; RINEX dosyaları radyan içerir.)

```python
record = """\
G05 2024 04 09 00 00 00-1.684399321680E-04-1.364242052660E-12 0.000000000000E+00
     5.300000000000E+01 6.603125000000E+01 4.484472510570E-09 3.522187106370E-02
     3.660097718240E-06 5.744837224480E-03 9.879469871520E-06 5.153588378910E+03
     1.728000000000E+05-7.078051567080E-08-2.385419337790E+00 8.381903171540E-08
     9.706614199210E-01 1.938750000000E+02 1.233505491170E+00-8.106409093050E-09
     5.939533119680E-10 1.000000000000E+00 2.309000000000E+03 0.000000000000E+00
     2.000000000000E+00 0.000000000000E+00-1.071020960810E-08 5.300000000000E+01"""
names = """af0 af1 af2 iode crs dn m0 cuc e cus sqrta toe cic omega0 cis i0 crc omega omegadot
           idot codes week flag accuracy health tgd iodc""".split()
rows = [line[4:].ljust(76) if i else " " * 19 + line[23:] for i, line in enumerate(record.splitlines())]
fields = [row[19 * k:19 * k + 19] for row in rows for k in range(4)]
eph = dict(zip(names, [float(f) for f in fields if f.strip()]))

C, GM_GPS, OMEGA_E = 299792458.0, 3.986005e14, 7.2921151467e-5

def broadcast(p, t, gm=GM_GPS, we=OMEGA_E, show=False):
    """Earth-fixed position [m] and eccentric anomaly, equations (7.22) to (7.28)."""
    a = p["sqrta"] ** 2
    tk = (t - p["toe"] + 302400) % 604800 - 302400
    m = p["m0"] + (np.sqrt(gm / a ** 3) + p["dn"]) * tk
    ecc = kepler(m, p["e"])
    nu = np.arctan2(np.sqrt(1 - p["e"] ** 2) * np.sin(ecc), np.cos(ecc) - p["e"])
    phi = nu + p["omega"]
    s, k = np.sin(2 * phi), np.cos(2 * phi)
    du, dr, di = p["cus"] * s + p["cuc"] * k, p["crs"] * s + p["crc"] * k, p["cis"] * s + p["cic"] * k
    u, r, i = phi + du, a * (1 - p["e"] * np.cos(ecc)) + dr, p["i0"] + p["idot"] * tk + di
    xp, yp = r * np.cos(u), r * np.sin(u)
    om = p["omega0"] + (p["omegadot"] - we) * tk - we * p["toe"]
    if show:
        print(f"tk = {tk:.0f} s, a = {a:.3f} m, M = {m:.9f}, ecc. anomaly = {ecc:.9f}, nu = {nu:.9f} rad")
        print(f"phi = {phi:.9f} rad, du = {du:.4e} rad, dr = {dr:.3f} m, di = {di:.4e} rad")
        print(f"u = {u:.9f} rad, r = {r:.3f} m, i = {i:.9f} rad, node = {om % (2 * np.pi):.9f} rad")
    pos = np.array([xp * np.cos(om) - yp * np.cos(i) * np.sin(om), xp * np.sin(om) + yp * np.cos(i) * np.cos(om), yp * np.sin(i)])
    return pos, ecc

t = 2 * 86400 + 3600.0                            # Tuesday 01:00:00, seconds of week
pos, ecc = broadcast(eph, t, show=True)
print("position:", pos.round(3))
```

```text
tk = 3600 s, a = 26559473.179 m, M = 0.560338278, ecc. anomaly = 0.563406419, nu = 0.566482052 rad
phi = 1.799987543 rad, du = -7.6539e-06 rad, dr = -203.080 m, di = 2.6384e-08 rad
u = 1.799979889 rad, r = 26430272.875 m, i = 0.970663585 rad, node = 3.600816282 rad
position: [ 11825639.256 -10368746.13   21241532.057]
```

Bu sayıları, en azından ilk iki satır için, bir kez hesap makinesiyle izleyin. Ondan sonra efemeris size bir daha asla gizemli görünmeyecek.

Şimdi sonucu yazılımla ve CODE analiz merkezinin birkaç santimetre doğruluğundaki hassas yörüngesiyle ([Dach vd., 2026][dach-2026]) karşılaştırıyoruz:

```python
from pygnsslab import io
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.orbits.precise import PreciseEphemeris

nav = io.read_rinex_nav("tests/data/BRDC00IGS_R_20241000000_02H_MN.rnx.gz")
brd = BroadcastEphemeris(nav)
epoch = np.datetime64("2024-04-09T01:00:00")
print("difference to pygnsslab [m]:  ", (brd.state(["G05"], epoch)[0][0] - pos).round(6) + 0.0)

sp3 = io.read_sp3("tests/data/COD0OPSFIN_20241000000_ORB_sample.SP3.gz")
clk = io.read_rinex_clk("tests/data/COD0OPSFIN_20241000000_CLK_sample.CLK.gz")
precise = PreciseEphemeris(sp3, clk)
p, dt_precise, v = precise.state(["G05"], epoch, velocity=True)
p, v = p[0], v[0] + np.cross([0, 0, OMEGA_E], p[0])          # inertial velocity (7.17)
radial = p / np.linalg.norm(p)
cross = np.cross(p, v) / np.linalg.norm(np.cross(p, v))
along = np.cross(cross, radial)
print("G05, broadcast - precise [m]: radial {:.2f}, along {:.2f}, cross {:.2f}".format(*[(pos - p) @ x for x in (radial, along, cross)]))

sats = [f"G{k:02d}" for k in range(1, 33)]
b, p = brd.state(sats, epoch)[0], precise.state(sats, epoch)[0]
v = precise.state(sats, epoch, velocity=True)[2] + np.cross([0, 0, OMEGA_E], p)
radial = p / np.linalg.norm(p, axis=1)[:, None]
cross = np.cross(p, v) / np.linalg.norm(np.cross(p, v), axis=1)[:, None]
diff = np.array([np.sum((b - p) * x, axis=1) for x in (radial, np.cross(cross, radial), cross)])
diff = diff[:, np.isfinite(diff[0])]
print(f"{diff.shape[1]} satellites, mean [m]:", diff.mean(axis=1).round(2), " standard deviation:", diff.std(axis=1).round(2))

antex = io.read_antex("tests/data/igs20_2309_satellites_sample.atx.gz")
offset = np.array([2.546 * antex.satellite(s, epoch).pco("G01")[2] - 1.546 * antex.satellite(s, epoch).pco("G02")[2]
                   for s, ok in zip(sats, np.isfinite(b[:, 0])) if ok])
print(f"antenna offsets {offset.min():.1f} to {offset.max():.1f} m; radial difference + offset: mean {np.mean(diff[0] + offset):.2f} m, standard deviation {np.std(diff[0] + offset):.2f} m")
```

```text
difference to pygnsslab [m]:   [0. 0. 0.]
G05, broadcast - precise [m]: radial -0.62, along -0.42, cross 0.72
31 satellites, mean [m]: [-1.3   0.25  0.13]  standard deviation: [0.49 0.88 0.36]
antenna offsets 0.6 to 2.0 m; radial difference + offset: mean -0.01 m, standard deviation 0.11 m
```

Birinci fark mikrometreye kadar sıfır: formüller eksiksiz. İkincisi yaklaşık bir metre; bu, yayın yörüngesinin tipik hatasıdır.

Bütün uyduların istatistiği daha fazlasını söylüyor. Radyal farkların ortalaması sıfır değil, $-1.3$ m. Bu bir hata değildir. Yayın efemerisi *antenin*, hassas yörünge *kütle merkezinin* konumunu verir; anten de uydunun
Dünya'ya bakan yüzüne takılıdır. Bir kalibrasyon dosyasındaki anten ofsetlerini eklersek ([11. bölüm](11-antennas.md); çarpanlar, [8. bölümdeki](08-observation-equations.md) ionosphere-free kombinasyonun
çarpanlarıdır) ortalama kaybolur ve saçılma 11 cm'ye iner. Demek ki yayın yörüngelerinin en iyi olduğu doğrultu radyal doğrultudur; en önemli doğrultu da odur. Saçılma, öngörü hatalarının biriktiği yörünge boyunca en büyüktür.

### Hangi kayıt?

Bir navigasyon dosyasında her uydu için çok sayıda kayıt bulunur. GPS için iyi bir kural, sağlıklı kayıtlar arasından $t_{oe}$ referans zamanı $t$'ye en yakın olanı almaktır. Uydurulan yörünge bu zamandan iki saat öncesi ile iki saat sonrası arasında geçerlidir
([IS-GPS-200][is-gps-200]). Galileo ve BeiDou $t_{oe}$'den geleceğe doğru öngörür; bu yüzden $t_{oe}\le t$ koşulunu sağlayan en yeni kayıt alınır. Aralığın dışında hata hızla büyür, çünkü değiştirilmiş bir elips
uzun süreli bir yörünge modeli değildir. Kayıtlarda bir *veri sürüm numarası* (issue of data, IODE) bulunur: her yeni takımla değişen bir sayı. Bir takımın bütün parçaları aynı sürüm numarasını taşımalıdır.

### Galileo, BeiDou, QZSS, NavIC

Bunlar aynı algoritmayı küçük farklarla kullanır ([Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]; [IS-QZSS-PNT][is-qzss-pnt]; [NavIC ICD][navic-icd]):

| | GPS, QZSS, NavIC | Galileo | BeiDou |
|---|---|---|---|
| $GM$ [m³/s²] | $3.986005\times10^{14}$ | $3.986004418\times10^{14}$ | $3.986004418\times10^{14}$ |
| $\omega_e$ [rad/s] | $7.2921151467\times10^{-5}$ | aynı | $7.292115\times10^{-5}$ |
| $t_{oe}$'nin zamanı | GPS zamanı | Galileo zamanı, bu amaç için GPS zamanına eşit | BeiDou zamanı = GPS zamanı $-14$ s |
| mesajlar | LNAV; daha yenisi CNAV, $a$ ve $\Delta n$'nin değişim hızlarıyla | farklı saat verileriyle I/NAV ve F/NAV | D1, D2; daha yenisi CNAV |

BeiDou'nun 14 s'si sık rastlanan bir hata kaynağıdır. Bir uydu bu sürede 40 ila 55 km yol alır.

### BeiDou'nun yer sabit (geostationary) uyduları

Eğim sıfıra yakınsa düğüm iyi tanımlı değildir: neredeyse çakışan iki düzlem bir yerlerde kesişir ve çok küçük bir eğiklik, kesişme doğrusunu derecelerce kaydırır. $\Omega_0$, $i_0$ ve $\omega_p$'nin veriye uydurulması kararsız hale gelir. BeiDou
bu yüzden yer sabit uyduları için bir hileye başvurur ([BeiDou ICD][beidou-icd]). Yörünge, ekvatora göre $5^\circ$ yatırılmış yardımcı bir çerçevede anlatılır. Bu çerçevede eğim yaklaşık 5° olur ve her şey iyi tanımlıdır.

Kullanıcı 1 ile 5 arasındaki adımları her zamanki gibi hesaplar. 6. adımda Dünya'nın $t_k$ süresindeki dönmesi atlanır:

```math
\Omega_k = \Omega_0+\dot\Omega\,t_k-\omega_e\,t_{oe} ,
\tag{7.29}
```

Böylece (7.28), $t_{oe}$'den sonra dönmeyen yardımcı çerçevede bir $\mathbf r_{\text{aux}}$ konumu verir. Ardından çerçevenin eğikliği ve Dünya'nın $t_{oe}$'den beri dönmesi hesaba katılır:

```math
\mathbf r = \mathbf R_3(\omega_et_k)\,\mathbf R_1(-5^\circ)\,\mathbf r_{\text{aux}} .
\tag{7.30}
```

```python
table = nav["C"]

def rot1(w): return np.array([[1, 0, 0], [0, np.cos(w), np.sin(w)], [0, -np.sin(w), np.cos(w)]])
def rot3(w): return np.array([[np.cos(w), np.sin(w), 0], [-np.sin(w), np.cos(w), 0], [0, 0, 1]])

we, gm = 7.292115e-5, 3.986004418e14              # constants of BeiDou
epoch_c = np.datetime64("2024-04-09T00:30:00")
row = table.select("C03", epoch_c)
geo = {k: float(table[k][row]) for k in names[3:] if k in table.columns}
tk = float((epoch_c - table["toe_time"][row]) / np.timedelta64(1, "s"))      # toe_time is given in GPS time
t = geo["toe"] + tk
print(f"tk = {tk:.0f} s, inclination in the message {np.degrees(geo['i0']):.2f} deg")
aux, _ = broadcast(geo | {"omegadot": geo["omegadot"] + we}, t, gm, we)      # cancels the rate -we in (7.27)
r = rot3(we * tk) @ rot1(np.radians(-5)) @ aux
print("position [km]             ", (r / 1000).round(3), " latitude", round(np.degrees(np.arcsin(r[2] / np.linalg.norm(r))), 2), "deg")
print("difference to pygnsslab [m]", (brd.state(["C03"], epoch_c)[0][0] - r).round(4) + 0.0)
wrong, _ = broadcast(geo, t, gm, we)
print("error without the special step [km]", round(np.linalg.norm(wrong - r) / 1000))
```

```text
tk = 1786 s, inclination in the message 6.22 deg
position [km]              [-14691.681  39495.121  -1158.437]  latitude -1.57 deg
difference to pygnsslab [m] [0. 0. 0.]
error without the special step [km] 3251
```

Referans zamanı BeiDou zamanıyla 00:00'dı; bu, GPS zamanıyla 00:00:14 demektir. $t_k$'nin 1800 s değil 1786 s olması bundandır. Uydunun enlemi sıfır değil: işletenler, düzeltmeler yakıt harcattığı için, yer sabit
yörüngelerin eğiminin bir iki derece kaymasına izin verir.

## 7.8 GLONASS: bir durum vektörü ve bir integratör

GLONASS yörünge elemanları yayınlamaz. Her 30 dakikada bir, aralığın ortası için konumu, hızı ve Ay ile Güneş'in yol açtığı ivmeyi, hepsi Dünya'ya bağlı koordinatlarda olmak üzere yayınlar. Kullanıcı hareket denklemlerini en çok
15 dakika ileriye ya da geriye integre eder ([GLONASS ICD][glonass-icd], 2008).

Koordinatlar Dünya'ya bağlı olduğu için Newton yasasına iki terim daha gerekir. (7.17)'nin bir kez daha türevini alalım. $\mathbf v$ Dünya'ya bağlı hız ise uzaydaki ivme şöyledir:

```math
\ddot{\mathbf r}_{\text{inersiyal}} = \dot{\mathbf v} + 2\,\boldsymbol\omega_e\times\mathbf v + \boldsymbol\omega_e\times(\boldsymbol\omega_e\times\mathbf r) .
```

Bunu $\dot{\mathbf v}$ için çözelim. $\boldsymbol\omega_e = (0,0,\omega_e)$ ile son iki terim *Coriolis* ivmesine ve *merkezkaç* ivmesine dönüşür:

```math
-2\boldsymbol\omega_e\times\mathbf v = 2\omega_e\begin{pmatrix}v_y\\-v_x\\0\end{pmatrix}, \qquad
-\boldsymbol\omega_e\times(\boldsymbol\omega_e\times\mathbf r) = \omega_e^2\begin{pmatrix}x\\y\\0\end{pmatrix} .
```

Buna (7.19)'u ve yayınlanan, aralık boyunca sabit kabul edilen Ay ve Güneş ivmelerini, $\ddot x_{ms}, \ddot y_{ms}, \ddot z_{ms}$, ekleyince denklemler şu hali alır:

```math
\begin{aligned}
\dot v_x &= \Big[-\frac{GM}{r^3} - \frac32\frac{GMJ_2a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)+\omega_e^2\Big]x + 2\omega_ev_y+\ddot x_{ms}, \\
\dot v_y &= \Big[-\frac{GM}{r^3} - \frac32\frac{GMJ_2a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)+\omega_e^2\Big]y - 2\omega_ev_x+\ddot y_{ms}, \\
\dot v_z &= \Big[-\frac{GM}{r^3} - \frac32\frac{GMJ_2a_e^2}{r^5}\Big(3-\frac{5z^2}{r^2}\Big)\Big]z+\ddot z_{ms} .
\end{aligned}
\tag{7.31}
```

Sabitler Rus çerçevesi PZ-90'ın sabitleridir. İntegrasyon Runge-Kutta yöntemini (7.21) kullanır. Adım ne kadar büyük olabilir ve ne kadar süre integre edebiliriz?

```python
GM_R, AE_R, J2_R, WE_R = 3.9860044e14, 6378136.0, 1.0826257e-3, 7.292115e-5

def glonass_motion(luni_solar):
    def f(s):
        r, v = s[:3], s[3:]
        d = np.linalg.norm(r)
        q, z2 = 1.5 * GM_R * J2_R * AE_R ** 2 / d ** 5, 5 * (r[2] / d) ** 2
        acc = -GM_R / d ** 3 * r - q * r * np.array([1 - z2, 1 - z2, 3 - z2]) + luni_solar
        acc[:2] += WE_R ** 2 * r[:2] + 2 * WE_R * np.array([v[1], -v[0]])
        return np.concatenate([v, acc])
    return f

table = nav["R"]
toe, first = np.unique(table["toe_time"][table.rows("R05")], return_index=True)
rows = table.rows("R05")[first]
state = lambda i: np.array([table[k][rows[i]] for k in ("x", "y", "z", "vx", "vy", "vz")])
move = glonass_motion(np.array([table[k][rows[0]] for k in ("ax", "ay", "az")]))

best = rk4(move, state(0), 900.0, 900)
for steps in (3, 6, 15):
    print(f"15 minutes in {steps:2d} steps of {900 / steps:3.0f} s: error {np.linalg.norm((rk4(move, state(0), 900.0, steps) - best)[:3]) * 1000:8.3f} mm")
print("difference to pygnsslab [mm]:", round(1000 * np.linalg.norm(brd.state(["R05"], toe[0], 900.0)[0][0] - rk4(move, state(0), 900.0, 15)[:3]), 6))
for i in range(1, 5):
    minutes = (toe[i] - toe[0]) / np.timedelta64(60, "s")
    print(f"integrated {minutes:4.0f} min, distance from the broadcast position there: {np.linalg.norm((rk4(move, state(0), minutes * 60, int(minutes)) - state(i))[:3]):6.2f} m")
```

```text
15 minutes in  3 steps of 300 s: error  301.668 mm
15 minutes in  6 steps of 150 s: error   18.977 mm
15 minutes in 15 steps of  60 s: error    0.488 mm
difference to pygnsslab [mm]: 0.0
integrated   30 min, distance from the broadcast position there:   3.39 m
integrated   60 min, distance from the broadcast position there:  13.69 m
integrated   90 min, distance from the broadcast position there:  32.84 m
integrated  120 min, distance from the broadcast position there:  63.17 m
```

Söylediğimiz gibi, adımı yarıya indirmek hatayı 16 kat azaltıyor. 60 s ile hata yarım milimetre. Demek ki sorun integrasyonun kendisi değil. Ama başlangıç değerleri hatalıdır ve kuvvet modeli basitleştirilmiştir. 30 dakika
sonra bir sonraki kaydın konumunun birkaç metre yanına, iki saat sonra 60 m uzağına varıyoruz. Hata zamanın karesiyle büyüyor. 15 dakikalık sınırın nedeni budur.

GLONASS zamanı UTC'ye bağlıdır ve artık saniyeleri vardır ([2. bölüm](02-time.md)). SBAS uyduları da konum, hız ve ivme yayınlar, ama orada kullanıcı zamana göre 2. dereceden basit bir polinom hesaplar
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 12. bölüm).

## 7.9 Uydunun saati

### Polinom

Uydu saatindeki 1 ns'lik hata pseudorange'i 30 cm değiştirir. Atom saatleri serbest çalışır; uyduda düzeltilmezler. Bunun yerine mesaj, ne kadar yanlış olduklarını bildirir:

```math
dt^s = a_{f0}+a_{f1}(t-t_{oc})+a_{f2}(t-t_{oc})^2+\Delta t_{\text{rel}} .
\tag{7.32}
```

$t_{oc}$ saat verilerinin referans zamanıdır. Katsayılar sırasıyla saatin sapması (offset), kayma hızı (drift) ve bu hızın değişimidir. Örneğimizdeki G05 için $a_{f0}=-168.4$ µs'dir, bu 50 km eder; $a_{f1}=-1.4\times10^{-12}$'dir, bu da saatte 1.5 m eder.

### Görelilik: periyodik parça

Uydudaki saat, yerdekinden farklı işler. Hareket ettiği için yavaşlar, çekim alanında daha yüksekte olduğu için hızlanır. 2. bölüm bunun sabit kısmını türetir. Üreticiler bu kısmı, nominal frekansı biraz düşük tutarak giderir
([IS-GPS-200][is-gps-200]). Ama yörünge tam dairesel değildir. Yerberi yakınında uydu hem daha hızlıdır *hem de* çekim alanının daha derinindedir; ikisi de saati yavaşlatır. Yeröte yakınında bunun tersi olur. Buradan, periyodu bir
dolanım olan bir terim doğar ve bunu kullanıcının hesaplaması gerekir.

Birinci mertebeden, $r$ uzaklığında $v$ hızıyla giden bir saat, koordinat zamanına göre şöyle işler:

```math
\frac{d\tau}{dt} = 1-\frac{GM}{c^2r}-\frac{v^2}{2c^2} .
```

(7.8)'deki $v^2$ yerine konunca bu şu hali alır:

```math
\frac{d\tau}{dt} = 1-\frac{GM}{c^2}\Big(\frac2r-\frac1{2a}\Big) = \underbrace{1-\frac{3GM}{2c^2a}}_{\text{sabit}}-\frac{2GM}{c^2}\Big(\frac1r-\frac1a\Big) .
```

Sabit kısım nominal frekansın ve $a_{f1}$'in içindedir. Son terimi zamana göre integre edelim. $dt = (1-e\cos\mathcal E) d\mathcal E/n = (r/a) d\mathcal E/n$ eşitliğinden $\int\frac{dt}{r} = \mathcal E/(na)$ çıkar;
ayrıca $\int\frac{dt}{a} = t/a = (\mathcal E-e\sin\mathcal E)/(na)$'dır. İkisinin farkı $e\sin\mathcal E/(na)$ olur. Sonuç:

```math
\Delta t_{\text{rel}} = -\frac{2GM}{c^2}\,\frac{e\sin\mathcal E}{na} = -\frac{2\sqrt{GM}}{c^2}\,e\sqrt a\,\sin\mathcal E = F\,e\sqrt a\,\sin\mathcal E .
\tag{7.33}
```

Son adımlarda $n = \sqrt{GM/a^3}$ kullandık. $F = -2\sqrt{GM}/c^2 = -4.442807633\times10^{-10}$ $\mathrm{s\cdot m}^{-1/2}$ sabiti [IS-GPS-200][is-gps-200]'deki sabittir.

Yörünge elemanı içermeyen ikinci bir biçim daha vardır. Düzlemde $\mathbf r\cdot\dot{\mathbf r} = x\dot x+y\dot y$'dir. (7.9) ve (7.14) yerine konup sadeleştirilince
$\mathbf r\cdot\dot{\mathbf r} = na^2e\sin\mathcal E = \sqrt{GM a} e\sin\mathcal E$ elde edilir. Bunu (7.33) ile karşılaştırınca şu görülür:

```math
\Delta t_{\text{rel}} = -\frac{2\,\mathbf r\cdot\dot{\mathbf r}}{c^2} .
\tag{7.34}
```

Hassas yörüngelerde bu biçim kullanılır, çünkü orada konumlar ve hızlar bilinir, elemanlar bilinmez. Hız inersiyal hız olmalıdır. (Dünya'ya bağlı hızla da sonuç aynıdır, çünkü $\boldsymbol\omega_e\times\mathbf r$, $\mathbf r$'ye diktir.)

```python
def velocity(p, t, h=0.5):
    """Earth-fixed velocity by numerical differentiation of the position."""
    return (broadcast(p, t + h)[0] - broadcast(p, t - h)[0]) / (2 * h)

t = 2 * 86400 + 3600.0
F = -2 * np.sqrt(GM_GPS) / C ** 2
form1 = F * eph["e"] * eph["sqrta"] * np.sin(ecc)
form2 = -2 * pos @ velocity(eph, t) / C ** 2
print(f"F = {F:.9e}")
print(f"relativistic term: {form1 * 1e9:.4f} ns from (7.33), {form2 * 1e9:.4f} ns from (7.34) = {form1 * C:.3f} m")
print(f"largest value for e = 0.02: {-F * 0.02 * eph['sqrta'] * 1e9:.1f} ns = {-F * 0.02 * eph['sqrta'] * C:.1f} m")
dt = eph["af0"] + eph["af1"] * (t - eph["toe"]) + form1
print(f"clock error of G05: {dt * 1e6:.6f} us, pygnsslab {brd.state(['G05'], epoch)[1][0] * 1e6:.6f} us, precise {dt_precise[0] * 1e6:.6f} us")
print(f"broadcast - precise clock: {(dt - dt_precise[0]) * C:.2f} m")
```

```text
F = -4.442807633e-10
relativistic term: -7.0249 ns from (7.33), -7.0297 ns from (7.34) = -2.106 m
largest value for e = 0.02: 45.8 ns = 13.7 m
clock error of G05: -168.451868 us, pygnsslab -168.451868 us, precise -168.451649 us
broadcast - precise clock: -0.07 m
```

İki biçim birkaç pikosaniye ayrılıyor. Nedeni türetme değil, yörüngedir: (7.34) pertürbasyonları içerir, (7.33) onları göz ardı eder. GLONASS bir istisnadır. Yayınladığı saat parametreleri görelilik terimini zaten içerir, bu yüzden hiçbir şey
eklenmez. Hassas saat dosyaları ise bu terimi hiçbir sistem için *içermez* ([Kouba, 2015][kouba-2015], 5.3.4 kısmı): kabul edilen kurala göre (7.34)'ü kullanıcı ekler.

### Grup gecikmeleri: saat hangi sinyale ait?

Bir uydunun sinyalleri antenden tam aynı anda çıkmaz. Elektronik devreler her birini farklı, birkaç nanosaniye geciktirir. Bu yüzden bir uydunun "saat hatası" ancak bir sinyalle birlikte tanımlıdır. GPS'te yayınlanan saat, L1 ve L2 üzerindeki
P(Y) kodlarının ionosphere-free kombinasyonuna (8. bölüm) aittir ([IS-GPS-200][is-gps-200]). Bu kombinasyonu kullananlara düzeltme gerekmez. Öteki herkese gerekir.

$\tau_1$ ve $\tau_2$ iki sinyalin gecikmeleri olsun. $\gamma = (f_1/f_2)^2$ ile kombinasyonun gecikmesi şöyledir:

```math
\tau_{IF} = \frac{\gamma\tau_1-\tau_2}{\gamma-1} .
```

L1 sinyalinin buna göre gecikmesi ise şöyledir:

```math
\tau_1-\tau_{IF} = \frac{(\gamma-1)\tau_1-\gamma\tau_1+\tau_2}{\gamma-1} = \frac{\tau_1-\tau_2}{1-\gamma} \equiv T_{GD} ,
\qquad \tau_2-\tau_{IF} = \gamma\,T_{GD} .
\tag{7.35}
```

$T_{GD}$ mesajdaki **grup gecikmesi parametresidir** (timing group delay); G05 için $-10.7$ ns, yani $-3.2$ m'dir. Daha geç çıkan bir sinyal, saati geri kalmış bir uydunun sinyali gibi görünür. Bu yüzden yalnız L1 kodunu kullanan
$dt^s-T_{GD}$, yalnız L2'yi kullanan $dt^s-\gamma T_{GD}$ saat hatasını kullanır. Ionosphere-free kombinasyonda düzeltmeler olması gerektiği gibi birbirini götürür. Galileo'da böyle iki değer vardır: F/NAV mesajının saati için
BGD(E1,E5a), I/NAV mesajınınki için BGD(E1,E5b) ([Galileo OS SIS ICD][galileo-icd]). BeiDou'nun saati tek bir sinyale, B3I'ya aittir; $T_{GD1}$ ve $T_{GD2}$, B1I ve B2I'nın buna göre gecikmeleridir ([BeiDou ICD][beidou-icd]).

**Daha yeni sinyaller.** $T_{GD}$ P(Y) koduna aittir. GPS'in sivil sinyalleri için yeni mesajlar (CNAV) her sinyale birer sabit daha içerir: **sinyaller arası düzeltme** (inter-signal correction) $\text{ISC}_i=\tau_1-\tau_i$, yani L1 P(Y) gecikmesi eksi
$i$ sinyalinin gecikmesi. Yalnız bu sinyali kullanan için saat şöyledir ([IS-GPS-200][is-gps-200], [IS-GPS-705][is-gps-705]):

```math
dt^s_i = dt^s-T_{GD}+\text{ISC}_i , \qquad i = \text{L1 C/A},\ \text{L2C},\ \text{L5 I},\ \text{L5 Q} .
```

L5 için bunun yerini tutan bir şey yoktur: (7.35) yalnız L1 ve L2 için geçerlidir ve tek başına $T_{GD}$ ile, frekanslarla ölçeklense bile, L1 ve L5'ten bulunan konumlar 8 ila 10 m yanlış olur. BeiDou da yeni sinyallerinin gecikmelerini yeni
mesajlarında gönderir: B1C ile B2a'nın (pilot bileşenleri için) ve B2b'nin B3I'ya göre $T_{GD}$ değerleri, B1C ve B2a'nın veri bileşenleri için bir ISC ([BeiDou ICD][beidou-icd]). Bunları sıfır saymak yaklaşık 20 m'ye mal olur. Bütün bu mesajlar yalnız RINEX 4
dosyalarında bulunur, RINEX 3'te bulunmaz ([Gini ve Hauschild, 2024][gini-hauschild-2024]).

$T_{GD}$, P(Y) koduna ya da yaklaşık olarak C/A koduna uygulanır. Daha çok sinyal ve daha yüksek doğruluk için bias dosyaları kullanılır, bkz. [8. bölüm](08-observation-equations.md).

## 7.10 Sinyal ne zaman gönderildi?

Konum, *gönderilme* anı için gerekir. Sinyal yaklaşık 70 ms yol alır ve uydu bu sürede 270 m ilerler. Gönderilme anını nasıl buluruz?

**Pseudorange ile.** Şık yol budur. (6.17) tanımına göre pseudorange $P = c(\tilde t_r-\tilde t^s)$'dir. Burada $\tilde t_r$ alıcı saatinin okuması, yani ölçü dosyasındaki zaman, $\tilde t^s$ ise uydu saatinin gönderilme
anındaki okumasıdır. Buradan şu çıkar:

```math
\tilde t^s = \tilde t_r-\frac Pc, \qquad t_e = \tilde t^s-dt^s .
\tag{7.36}
```

Alıcı saatinin hatası ortadan kalktı! Bu hata $\tilde t_r$'nin de $P$'nin de içinde aynı biçimde bulunur. $dt^s$'yi hesaplamak için aslında $t_e$ gerekir, ama saat hatası o kadar yavaş değişir ki $\tilde t^s$ anındaki değeri yeterince iyidir:
$10^{-11}$'lik bir kayma hızının bir milisaniyelik zaman hatasıyla çarpımı yok denecek kadar küçüktür.

**Geometri ile.** Pseudorange yoksa (öngörülerde ya da bazı programlarda faz için) şu denklemi çözeriz:

```math
t_e = t_r-\frac{\rho}{c}, \qquad \rho = \lvert\mathbf r^s(t_e)-\mathbf r_r(t_r)\rvert
\tag{7.37}
```

Çözüm iterasyonla bulunur; başlangıçta yolculuk süresi 0.07 s alınır. Hata her adımda $\dot\rho/c$ çarpanıyla, yani $3\times10^{-6}$'dan küçük bir çarpanla küçülür. İki üç adım yeter. Burada $t_r$ *gerçek* alınma anı olmalıdır. Alıcı saati 1 ms yanlışsa
ve bunu düzeltmezsek uzaklık 0.8 m'ye kadar yanlış olur, çünkü uzaklık yaklaşık 800 m/s'ye varan bir hızla değişir.

## 7.11 Sinyal yoldayken Dünya döner

Yayın efemerisinin algoritması konumu, gönderilme anı $t_e$'nin Dünya'ya bağlı çerçevesinde verir. Alıcının konumu ise alınma anının Dünya'ya bağlı çerçevesindedir. Bu iki an arasında çerçeve şu kadar dönmüştür:

```math
\omega_e\tau = 7.29\times10^{-5}\cdot0.07 = 5\times10^{-6}\ \text{rad} .
```

Bu önemsiz görünür, ama uydunun uzaklığında 135 m eder. Yalnızca *aynı* çerçevedeki noktalar arasında uzaklık hesaplayabiliriz.

![Yolculuk süresinde çerçevenin dönmesi](figures/ch07-sagnac.svg)

*Kuzey Kutbu'nun üstünden bakış; dönme çok abartılmıştır. Sinyal uydudan S noktasında ayrılır ve alıcıyla, Dünya'nın onu bu arada taşıdığı yerde buluşur. Alınma anının Dünya'ya bağlı çerçevesinde uydu konumunun $\omega_e\tau$ kadar geri döndürülmesi gerekir.*

Uydunun konumunu alınma anının çerçevesinde yazalım. Bu çerçevenin eksenleri $\omega_e\tau$ kadar ileri dönmüştür; bu yüzden uzayda sabit bir noktanın koordinatları geriye döner:

```math
\mathbf r^s_{\text{(çerçeve: }t_r)} = \mathbf R_3(\omega_e\tau)\,\mathbf r^s_{\text{(çerçeve: }t_e)} =
\begin{pmatrix}\cos\omega_e\tau & \sin\omega_e\tau & 0\\ -\sin\omega_e\tau & \cos\omega_e\tau & 0\\ 0&0&1\end{pmatrix}\mathbf r^s .
\tag{7.38}
```

O zaman $\rho$, bu döndürülmüş konumun alıcıya uzaklığıdır.

Düzeltme bir formül olarak da yazılabilir. Küçük bir açı için uydu konumu $\delta\mathbf r = \omega_e\tau (y^s,-x^s,0)$ kadar değişir. (7.1), $\mathbf u = (\mathbf r^s-\mathbf r_r)/\rho$ ve $\tau = \rho/c$ ile şu bulunur:

```math
\delta\rho = \frac{\omega_e}{c}\big[(x^s-x_r)y^s-(y^s-y_r)x^s\big] = \frac{\omega_e}{c}\,(x^sy_r-y^sx_r) .
\tag{7.39}
```

Buna **Sagnac düzeltmesi** denir. Köşeli parantez, Dünya'nın merkezi, alıcı ve uydunun oluşturduğu üçgenin ekvator düzlemindeki izdüşümünün alanının iki katıdır. Doğudaki bir uydu için negatiftir: alıcı uyduya doğru ilerler, yol kısalır. En büyük
değer ekvatorda 40 m'dir.

Bütün uydular neredeyse aynı açıyla döner. Bu yüzden düzeltme unutulursa alıcının konumu da onlarla birlikte döner: 47° enleminde yaklaşık 25 m doğuya kayar.

```python
rcv = np.array([4331296.797, 567556.224, 4633134.157])           # station Zimmerwald
t_r = 2 * 86400 + 3600.0
tau = 0.07
for step in range(1, 5):
    sat, _ = broadcast(eph, t_r - tau)
    rho = np.linalg.norm(rot3(OMEGA_E * tau) @ sat - rcv)
    print(f"step {step}: travel time {tau * 1000:.9f} ms, distance {rho:.4f} m")
    tau = rho / C
without = np.linalg.norm(sat - rcv)
formula = OMEGA_E / C * (sat[0] * rcv[1] - sat[1] * rcv[0])
print(f"rotation changes the distance by {rho - without:.4f} m, formula (7.39): {formula:.4f} m")
```

```text
step 1: travel time 70.000000000 ms, distance 21251078.6983 m
step 2: travel time 70.885968380 ms, distance 21251079.1708 m
step 3: travel time 70.885969956 ms, distance 21251079.1708 m
step 4: travel time 70.885969956 ms, distance 21251079.1708 m
rotation changes the distance by 12.5565 m, formula (7.39): 12.5565 m
```

## 7.12 Hassas yörüngeler ve saatler

### Nereden gelirler

International GNSS Service (IGS), dünya çapında bir istasyon ağının ölçülerini toplar. Analiz merkezleri konum belirleme işini tersine çevirir: istasyonlar (neredeyse) bilinir; bilinmeyenler yörüngeler, uyduların ve istasyonların saatleri, Dünya'nın dönmesi
ve daha birçok şeydir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 34. bölüm). Yörüngeler, 7.6 kısmındaki bütün kuvvetlerle birlikte hareket denklemlerine uyar ([Yunck, 1996][yunck-1996]); güneş ışığının basıncını birkaç parametre anlatır.
Sonuçlar dosyalar halinde yayımlanır ([Kouba, 2015][kouba-2015]). GPS için şu doğruluklar verilir ([Johnston vd., 2017][johnston-2017]):

| ürün | ne zaman hazır | yörünge | uydu saati, RMS | uydu saati, standart sapma |
|---|---|---|---|---|
| yayın efemerisi, karşılaştırma için | gerçek zamanlı | 1 m | 5 ns (1.5 m) | 2.5 ns (75 cm) |
| ultra-rapid, öngörülen yarı | gerçek zamanlı | 5 cm | 3 ns (90 cm) | 1.5 ns (45 cm) |
| ultra-rapid, ölçülen yarı | 3 ila 9 saat sonra | 3 cm | 0.15 ns (4.5 cm) | 0.05 ns (1.5 cm) |
| rapid | 17 ila 41 saat sonra | 2.5 cm | 0.075 ns (2 cm) | 0.025 ns (0.8 cm) |
| final | 12 ila 18 gün sonra | 2 cm | 0.075 ns (2 cm) | 0.020 ns (0.6 cm) |

Yörünge değerleri tek bir koordinat içindir. (IGS'nin web sayfası final yörüngeler için de 2.5 cm verir.) Saatler için neden iki sayı var? Standart sapma, her uydu için bir sabit çıkarıldıktan sonra hesaplanır. Uydu saatindeki sabit bir hata ambiguity'nin bir
parçası gibi görünür; bu yüzden faz için küçük sayı, kod için büyük sayı geçerlidir. Öngörülen yörünge neredeyse ölçülen kadar iyidir, çünkü hareket yasalarından çıkar. Öngörülen saat ise 20 ila 30 kat daha kötüdür: saat böyle bir yasaya uymaz.

Analiz merkezleri tek tek kendi ürünlerini de yayımlar; bunların birçoğu bütün uydu sistemlerini kapsar.

**SP3** formatı ([Hilla, 2016][hilla-2016]) her uydu için koordinatları kilometre, saat hatasını mikrosaniye olarak, 15 ya da 5 dakikada bir verir:

```
*  2024  4  8 23  0  0.00000000
PG01  17987.489704  11055.892095 -16675.413688    178.742269
PG02   7665.258546  13746.552036 -20955.612118   -456.621938
```

Dört kural önemlidir ([Kouba, 2015][kouba-2015], 5. kısım):

* Konumlar uydunun **kütle merkezinin** konumlarıdır, çünkü hareket denklemlerine göre hareket eden nokta budur. Sinyal ise bir ila üç metre ötedeki antenden gelir. [11. bölüm](11-antennas.md) birinden ötekine nasıl geçildiğini gösterir.
* Çerçeve ITRS'nin bir gerçekleştirimidir, örneğin IGS20, ve her epokta Dünya'ya bağlıdır.
* Zaman GPS zamanıdır.
* Saatler belirli kod sinyallerinin ionosphere-free kombinasyonuna aittir ve periyodik görelilik terimini içermez.

### Polinomlarla enterpolasyon

Bize konum gönderilme anı için, örneğin 01:00:12.93 için gerekir, ama dosyada yalnızca 01:00 ve 01:05 vardır. Yörüngenin iki noktası arasındaki düz çizgi ortada $\tfrac18\cdot0.565\cdot300^2$ m = 6 km'ye kadar yanlış olurdu (alıştırma 7.7). Daha çok nokta ve
düzgün bir eğri gerekir.

$m+1$ noktadan, yani $(t_j, f_j)$'lerden, derecesi $m$ olan tam bir tane polinom geçer. Katsayılarını çözmemiz gerekmez. Lagrange'ın düşüncesi, her dayanak noktası (node) $j$ için, bu noktada 1, bütün ötekilerde 0 olan bir polinom kurmaktı:

```math
\ell_j(t) = \prod_{\substack{k=0\\k\ne j}}^{m}\frac{t-t_k}{t_j-t_k}, \qquad p(t) = \sum_{j=0}^{m} f_j\,\ell_j(t) .
\tag{7.40}
```

$t=t_j$'de $\ell_j$'nin bütün çarpanları 1'dir. Öteki her dayanak noktasında çarpanlardan biri 0'dır. Demek ki $p$ bütün noktalardan geçer ve derecesi $m$'dir. Hepsi bu kadar.

**Hata ne kadar büyük?** $f$ gerçek fonksiyon olsun. Dayanak noktaları arasında bir $t$ noktası seçelim ve $g(s) = f(s)-p(s)-K\prod_k(s-t_k)$ fonksiyonuna bakalım; $K$'yi $g(t)=0$ olacak biçimde seçelim. O zaman $g$'nin $m+2$ sıfırı vardır: $m+1$ dayanak
noktası ve $t$. Bir fonksiyonun iki sıfırı arasında türevinin de bir sıfırı bulunur. Bunu $m+1$ kez yineleyince, $g$'nin $m+1$. mertebeden türevinin aralıkta en az bir $\xi$ sıfırı olduğu görülür. $p$ polinomunun derecesi $m$ olduğundan bu mertebeden türevi
sıfırdır, çarpımınki ise $(m+1)!$'dir. Bu yüzden $K = f^{(m+1)}(\xi)/(m+1)!$ olur ve hata şöyle bulunur:

```math
f(t)-p(t) = \frac{f^{(m+1)}(\xi)}{(m+1)!}\,\prod_{k=0}^{m}(t-t_k) .
\tag{7.41}
```

Bu formülden iki şey çıkar:

1. **Orta, uçlardan iyidir.** $\Delta$ aralıklı 11 dayanak noktası için çarpım, ortadaki noktaların tam arasında yaklaşık $5\times10^3 \Delta^{11}$, ilk ve son aralıkta $3\times10^5 \Delta^{11}$'dir, yani 67 kat büyüktür. Dosyadaki küçük hatalar için de aynısı olur.
   Ortada $\ell_j$ ağırlıklarının mutlak değerlerinin toplamı en çok 1.6'dır. Uçlara yakın 30'a ulaşır; öyle ki dayanak noktalarındaki 1 mm'lik hatalar 3 cm olabilir.
2. **Yavaş fonksiyonlar daha kolaydır.** Yörünge, açısal hızı $n$ olan bir salınımdır; bu yüzden $m+1$. mertebeden türevi yaklaşık $a n^{m+1}$'dir. Dünya'ya bağlı çerçevede koordinatlar Dünya'nın dönmesini de içerir ve en hızlı parçanın açısal hızı
   $n+\omega_e = 1.5 n$ olur. O zaman 11. mertebeden türev $1.5^{11}$ = 86 kat büyüktür. (Dışmerkezliğin de benzer bir etkisi vardır, çünkü $2n$, $3n$ gibi hızlarla küçük salınımlar ekler.)

İkinci noktadan bir hile çıkar. Enterpolasyondan önce Dünya'nın dönmesini gideririz: her dayanak noktasının konumunu, kendi zamanı $t_j$'nin çerçevesinden istenen $t$ zamanının çerçevesine döndürürüz:

```math
\mathbf r'_j = \mathbf R_3\big(\omega_e(t-t_j)\big)\,\mathbf r_j ,
\tag{7.42}
```

Sonra $\mathbf r'_j$'leri enterpole ederiz. Artık koordinatlar yörüngeyi dönmeyen bir çerçevede anlatır ve $t$ anında bu çerçeve Dünya'ya bağlı çerçeveyle çakışır. Bu yüzden geri döndürmeye gerek yoktur. [Schenewerk (2003)][schenewerk-2003] bu tür yolları karşılaştırır.

Birinci noktadan bir kural çıkar: **üç günün dosyalarını kullanın**. Günün ilk ölçüsü olan 00:00 için pencere, bir önceki günden beş dayanak noktası ister; günün sonunda da bir sonraki günden beş nokta ister.

Bunu gerçek bir dosyayla sınıyoruz. Dosyada 5 dakikada bir konum var. Bunların yalnızca üçte birini dayanak noktası olarak alıyor ve enterpole edilen konumları, dışarıda bıraktıklarımızla karşılaştırıyoruz:

```python
def lagrange(nodes, values, x):
    out = 0.0
    for j in range(len(nodes)):
        others = np.delete(nodes, j)
        out = out + values[j] * np.prod((x - others) / (nodes[j] - others))
    return out

times = (sp3.epochs - sp3.epochs[0]) / np.timedelta64(1, "s")
def interpolation_error(n_nodes, minute, turn=True):
    """RMS over all satellites of the 3D interpolation error [mm]; nodes every 15 minutes from 0 on."""
    nodes = times[: 3 * n_nodes : 3]
    values = sp3.pos[: 3 * n_nodes : 3]
    x = minute * 60.0
    if turn:
        values = np.array([p @ rot3(OMEGA_E * (x - tj)).T for p, tj in zip(values, nodes)])
    d = lagrange(nodes, values, x) - sp3.pos[minute // 5]
    return 1000 * np.sqrt(np.mean(np.sum(d ** 2, axis=1)))

print("nodes  rotation removed   first interval   middle  [mm]")
for n_nodes, first, middle in ((7, 5, 40), (9, 5, 55), (11, 5, 80)):
    for turn in (True, False):
        print(f"{n_nodes:4d} {str(turn):>14s} {interpolation_error(n_nodes, first, turn):18.1f} {interpolation_error(n_nodes, middle, turn):10.1f}")
print("one hour after the last of 11 nodes [m]:", round(interpolation_error(11, 210) / 1000, 1))
```

```text
nodes  rotation removed   first interval   middle  [mm]
   7           True              445.1       47.7
   7          False             1313.8      140.8
   9           True               20.6        1.5
   9          False               45.2        2.0
  11           True               32.0        1.5
  11          False               32.0        1.5
one hour after the last of 11 nodes [m]: 526.6
```

![Pencere içinde enterpolasyon hatası](figures/ch07-interpolation.svg)

*15 dakikada bir dayanak noktasıyla enterpolasyon hatası, 32 GPS uydusu için (konumun RMS'i). 7 noktayla polinom yörüngeyi yeterince iyi izlemez. 11 noktayla sonucu dosyanın kendi hataları sınırlar: kesin, simüle edilmiş bir yörüngeyle hesaplanan kesikli çizgiyle
karşılaştırın. Her durumda pencerenin uçları ortasından çok daha kötüdür. 1.1 h'deki küçük tepe gece yarısındadır; orada, birbirine kusursuz oturmayan iki günün yörüngeleri buluşur.*

Sonuçlar kuramla uyuşuyor. 11 noktanın ortasında hata bir iki milimetredir; bu, dosyanın kendi düzensizliklerinin büyüklüğüdür. İlk aralıkta birkaç santimetredir. Dayanak noktalarının dışında polinom işe yaramaz. 7 noktada, 9 noktada ise kenarda, dönmenin
giderilmesi hatayı iki ila üç kat azaltır. 11 noktada bunun bu düzeyde artık önemi yoktur, çünkü dosyanın hataları daha büyüktür.

**Hız**, birbirine yakın iki zaman için enterpolasyon yapılıp farkın aralığa bölünmesiyle elde edilir.

### Saatlerin enterpolasyonu

Saat yörünge değildir. Onu düzgün tutan bir diferansiyel denklem yoktur. Atom saati, sarhoş bir yürüyüşçü gibi, sürekli küçük rastgele adımlar atar ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 5. bölüm); böyle noktalardan geçirilen yüksek
dereceli bir polinom çılgınca salınırdı. Saatler için en yakın iki değeri ve bir doğruyu kullanırız. Hata o zaman noktaların aralığına ve saatin kalitesine bağlıdır:

```python
bias = clk.bias[:361] * C * 1000                  # 3 hours of 30 s satellite clocks [mm]
print("nodes every   interpolation error [mm]:  best   median   worst satellite")
for step in (2, 10, 30):
    x = np.arange(bias.shape[0])
    rms = np.array([np.sqrt(np.mean((np.interp(x, x[::step], y[::step]) - y)[x % step != 0] ** 2)) for y in bias.T])
    order = np.argsort(rms)
    print(f"{step * 30:6d} s {rms[order[0]]:33.1f} {np.median(rms):8.1f} {rms[order[-1]]:7.1f}   ({clk.sats[order[0]]}, {clk.sats[order[-1]]})")
```

```text
nodes every   interpolation error [mm]:  best   median   worst satellite
    60 s                               1.2      2.2    28.0   (G26, G05)
   300 s                               1.6      3.8    58.1   (G26, G05)
   900 s                               2.4      5.5    68.1   (G26, G17)
```

Değerler arasında 5 dakika varken medyan hata 4 mm'dir, ama eski saatli uydularda birkaç santimetreye ulaşır. Bu, fazın gürültüsünden çok daha büyüktür. Precise point positioning'de değerleri 30 s'de, hatta 5 s'de bir verilen saat dosyalarının
kullanılması bundandır ([Kouba, 2015][kouba-2015]).

Yörüngeler ve saatler aynı kaynaktan gelmelidir ([Kouba, 2015][kouba-2015], 5.3 kısmı). Analiz merkezi ikisini birlikte kestirir ve yörüngedeki küçük bir radyal hatayı saati dengeler. Bir merkezin yörüngesini başka bir merkezin saatiyle karıştırmak bu
dengeyi bozar.

## 7.13 Gözlemcinin gördüğü

### Doğuş ve batış

Dünya'nın merkezi, alıcı ve uydunun oluşturduğu üçgeni ele alalım. $R$ Dünya'nın, $a$ yörüngenin yarıçapıdır. Alıcıdaki açı $90^\circ+E$'dir. $\eta$ uydudaki açı (**nadir açısı**), $\psi$ de Dünya'nın merkezindeki açı olsun. Sinüs teoremi şunu verir:

```math
\sin\eta = \frac Ra\cos E, \qquad \psi = 90^\circ-E-\eta .
\tag{7.43}
```

GPS'te ufuktaki bir uydu ($E=0$) için $\eta$ = 13.9° ve $\psi$ = 76.1°'dir. Bir uydudan, Dünya'nın $\psi$ yarıçaplı bir küre kapağı, yani yüzeyinin $(1-\cos\psi)/2$ = %38'i görünür. Demek ki önünde engel bulunmayan bir alıcı, bütün yerler üzerinden ortalama
alındığında, bir uydu sisteminin uydularının %38'ini görür. 31 GPS uydusundan bu 12 uydu eder; 10° yükseklik açısının üzerinde yaklaşık 9'dur.

Orta Avrupa'da doğuştan batışa bir geçiş yaklaşık yedi saate kadar sürer, ekvator yakınında daha uzun olabilir. Yörüngelerin eğimi 55 ile 65° arasındadır, bu yüzden uydular hiçbir zaman kutbun üzerinden geçmez. Orta Avrupa'daki bir gözlemci gökyüzünün
kuzeyinde, hiç uydu görünmeyen bir boşluk görür. Bir konumun kuzey ve doğu bileşenlerinin doğruluğunun farklı olmasının bir nedeni budur.

### Yer izi ve yinelenme

*Yer izi* (ground track), uydunun tam altındaki noktanın çizdiği yoldur. İnersiyal bir çerçevede bu bir büyük daire olurdu, ama Dünya altta döner. Bir dolanım sonra düğüm $\omega_eT_{\text{rev}}$ kadar batıya kaymıştır.

Periyodun yıldız gününe oranı basitse iz kapanır. GPS'te periyot yarım yıldız günüdür (yıldız günü 23 h 56 min 4 s'dir). İki dolanım sonra uydu, aynı yıldız zamanında aynı yerin üzerindedir; bu da saatlerimize göre neredeyse dört dakika erkendir. Böylece aynı uydu
dağılımı, aynı multipath hatalarıyla birlikte, her gün dört dakika daha erken geri gelir. [24. bölüm](24-time-series.md) bunun koordinat serilerinde iz bıraktığını gösterir.

```python
GM_E, SIDEREAL = 3.986004418e14, 86164.0905
print("            a [km]   period        velocity   revolutions per sidereal day   repeats after [sidereal days]")
for name, axis, revs, days in (("GPS", 26560, 2, 1), ("GLONASS", 25510, 17, 8), ("Galileo", 29600, 17, 10), ("BeiDou MEO", 27906, 13, 7), ("GEO, IGSO", 42164, 1, 1)):
    T = 2 * np.pi * np.sqrt((axis * 1e3) ** 3 / GM_E)
    print(f"{name:11s} {axis:6d}   {int(T // 3600):2d} h {T % 3600 / 60:4.1f} min   {np.sqrt(GM_E / axis / 1e3) / 1e3:.2f} km/s {SIDEREAL / T:12.4f}   ({revs}/{days} = {revs / days:.4f})   {days}")
```

```text
            a [km]   period        velocity   revolutions per sidereal day   repeats after [sidereal days]
GPS          26560   11 h 58.0 min   3.87 km/s       2.0002   (2/1 = 2.0000)   1
GLONASS      25510   11 h 15.8 min   3.95 km/s       2.1250   (17/8 = 2.1250)   8
Galileo      29600   14 h  4.7 min   3.67 km/s       1.7001   (17/10 = 1.7000)   10
BeiDou MEO   27906   12 h 53.2 min   3.78 km/s       1.8572   (13/7 = 1.8571)   7
GEO, IGSO    42164   23 h 56.1 min   3.07 km/s       1.0000   (1/1 = 1.0000)   1
```

![Bir GPS, bir Galileo, bir IGSO ve bir GEO uydusunun yer izleri](figures/ch07-ground-tracks.svg)

*Simüle edilmiş yer izleri. GPS: iki dolanım; iz bir yıldız günü sonra kapanır. Galileo: on günün birincisi. Eğik jeosenkron uydu bir sekiz çizer, yer sabit uydu yerinde durur.*

GPS uyduları bir günde yinelenir; bu yüzden elverişsiz bir geometri her gün aynı yerde geri gelir. Sonraki sistemler bundan kaçınır. Tam yarım yıldız günlük periyodun bir sakıncası daha vardır: Dünya'nın düzensiz çekim alanı uyduyu her seferinde aynı yerlerde ve aynı
yönde iter (*rezonans*), bu yüzden yörüngelerin daha sık düzeltilmesi gerekir.

## 7.14 Güneş ve Ay

Sonraki bölümlerdeki bazı modeller Güneş'in ve Ay'ın konumlarını ister: katı Yer gelgitleri ([12. bölüm](12-tides.md)), güneş panellerini Güneş'e çeviren uyduların duruşu ([11. bölüm](11-antennas.md)) ve bir uydunun Dünya'nın gölgesinde olup olmadığı. Bunların hiçbiri
yüksek doğruluk istemez. Gelgit yer değiştirmesi yaklaşık 30 cm'dir ve $1/d^3$ ile orantılıdır. $d$ uzaklığındaki %0.1'lik bir hata onu %0.3, yani 1 mm değiştirir. Demek ki kısa seriler yeter ([Montenbruck ve Gill, 2000][montenbruck-gill-2000]).

**Güneş** kolaydır, çünkü bütün araçlar elimizde. Dünya'dan bakıldığında Güneş, dışmerkezliği $e$ = 0.0167 olan bir Kepler elipsi üzerinde hareket eder. Küçük $e$ için Kepler denklemini bir seriyle çözebiliriz. Birinci mertebeden $\mathcal E = M+e\sin M$'dir ve (7.11)
$\nu = M+2e\sin M+\tfrac54e^2\sin2M+\dots$ verir (ilk terim için alıştırma 7.6). Gerçek ve ortalama anomali arasındaki bu farka *merkez denklemi* (equation of the centre) denir. Derece olarak $2e$ = 1.915° ve $\tfrac54e^2$ = 0.020°'dir. (7.10)'dan da
$r = a(1+\tfrac12e^2-e\cos M-\tfrac12e^2\cos2M)$ çıkar. Güneş formüllerinin içindeki sayılar tam olarak bunlardır. $T$, 1 Ocak 2000, 12:00'den (TT) beri geçen zaman, yüzyıl (36 525 gün) olarak alınırsa:

```math
\begin{aligned}
M_\odot &= 357.5277^\circ + 35999.050^\circ\,T, \\
\lambda_\odot &= 280.460^\circ+36000.770^\circ\,T+1.9147^\circ\sin M_\odot+0.0200^\circ\sin2M_\odot, \\
r_\odot &= (1.000140-0.016709\cos M_\odot-0.000140\cos2M_\odot)\cdot149\,597\,870.7\ \text{km} .
\end{aligned}
\tag{7.44}
```

$\lambda_\odot$, Dünya'nın yörünge düzlemindeki, yani *ekliptikteki* boylamdır. Bu düzlem ekvatora göre $\varepsilon = 23.4393^\circ-0.0130^\circ T$ kadar yatıktır. Ekvatoral koordinatlar şöyledir:

```math
\mathbf r_\odot = r_\odot\begin{pmatrix}\cos\lambda_\odot\\ \cos\varepsilon\sin\lambda_\odot\\ \sin\varepsilon\sin\lambda_\odot\end{pmatrix} .
\tag{7.45}
```

Dünya'ya bağlı çerçeve için bunun ardından yıldız zamanı kadar bir dönme gelir (2. bölüm).

**Ay** çok daha düzensizdir, çünkü Güneş onun yörüngesini kuvvetle bozar. Boylamı yine ortalama bir boylam ile periyodik terimlerin toplamıdır. En büyükleri merkez denklemi (6.29°, 0.055'lik dışmerkezlikten), *eveksiyon* (1.27°) ve *varyasyon* (0.66°) terimleridir; son
ikisinin nedeni Güneş'tir. Enlemi, yörüngesinin ekliptiğe göre eğimi olan 5.1°'ye kadar çıkar. Uzaklığı 356 000 ile 407 000 km arasında değişir. Yaklaşık on beş terim, tam bir kurama göre doğrultuyu genellikle 0.1° (en kötü durumda 0.4°), uzaklığı genellikle 400 km (en kötü
durumda 1200 km, yani %0.3) doğrulukla verir. Bu terimleri olduğu gibi alıyoruz. Ay'ın gelgiti o zaman en çok %1, yani birkaç milimetre yanlış olur.

```python
from pygnsslab import gtime
from pygnsslab.orbits.sunmoon import sun_moon_inertial

T = float(gtime.julian_centuries_tt(epoch))
deg = np.pi / 180
ms = (357.5277 + 35999.050 * T) * deg
lam = (280.460 + 36000.770 * T + 1.9147 * np.sin(ms) + 0.0200 * np.sin(2 * ms)) * deg
r = (1.000140 - 0.016709 * np.cos(ms) - 0.000140 * np.cos(2 * ms)) * 149597870.7e3
eps = (23.4393 - 0.0130 * T) * deg
sun = r * np.array([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)])
s, m = sun_moon_inertial(epoch)
print(f"Sun:  declination {np.degrees(np.arcsin(sun[2] / r)):.2f} deg, distance {r / 1e9:.2f} million km, "
      f"direction differs from pygnsslab by {np.degrees(np.arccos(min(1.0, s @ sun / np.linalg.norm(s) / r))) * 3600:.1f} arc seconds")
print(f"Moon: distance {np.linalg.norm(m) / 1e6:.1f} thousand km, angle Sun - Moon {np.degrees(np.arccos(s @ m / np.linalg.norm(s) / np.linalg.norm(m))):.1f} deg")
```

```text
Sun:  declination 7.70 deg, distance 149.83 million km, direction differs from pygnsslab by 0.1 arc seconds
Moon: distance 360.6 thousand km, angle Sun - Moon 4.1 deg
```

Tarih rastgele seçildi. Güneş ile Ay arasındaki küçük açının bir nedeni var: birkaç saat önce Kuzey Amerika'da tam Güneş tutulması olmuştu.

## 7.15 Sık yapılan hatalar

* **Yanlış hafta ya da yanlış zaman ölçeği.** $t_k$, ±yarım haftalık aralığa indirgenmelidir. BeiDou zamanı GPS zamanından 14 s, GLONASS zamanı ise artık saniyeler kadar (özgün mesajda bir de üç saat) farklıdır.
* **Arayüz dokümanındakilerden başka sabitler.** $GM$ ve $\omega_e$ mesajın parametreleriyle bir bütündür.
* **Farklı çerçevelerdeki noktalar arasında uzaklık.** Alıcıya uzaklık hesaplanmadan önce uydu konumu yolculuk süresi kadar döndürülmelidir (7.38).
* **Görelilik teriminin unutulması ya da iki kez uygulanması.** GPS, Galileo ve BeiDou'nun yayın saatlerine ve bütün hassas saat dosyalarına bu terim gerekir, GLONASS'ın yayın saatine gerekmez.
* **$T_{GD}$'nin ionosphere-free kombinasyona uygulanması.** Yalnızca tek frekanslar için gerekir.
* **Kütle merkezi ile antenin karıştırılması.** Hassas yörüngeler birincisine, yayın yörüngeleri ikincisine aittir.
* **Dosyanın ucunda enterpolasyon.** Bir günün ilk ve son saati için komşu günlerin dosyaları gerekir.
* **Yayın parametrelerinin yörünge gibi kullanılması.** Bir mesajın elemanları birkaç saatliğine uyan bir eğriyi anlatır. Ardışık kayıtların $a$ ve $e$ değerleri sıçrar, oysa uydu sıçramaz.

## Özet

* Nokta kütlenin alanındaki hareket sabit bir düzlemde, Dünya'nın bir odağında bulunduğu bir elips üzerinde olur: $r = p/(1+e\cos\nu)$. Periyot $T_{\text{rev}} = 2\pi\sqrt{a^3/GM}$'dir.
* Zamandan konuma: önce $M = n(t-t_p)$, sonra Kepler denklemi $\mathcal E-e\sin\mathcal E=M$, sonra $x = a(\cos\mathcal E-e)$, $y = a\sqrt{1-e^2}\sin\mathcal E$, en son $\omega_p$, $i$, $\Omega$ ile ve Dünya'nın dönmesiyle yapılan döndürmeler.
* En büyük pertürbasyon Dünya'nın basıklığıdır. Yörünge düzlemini döndürür, $\dot\Omega = -\tfrac32J_2(a_e/a)^2n\cos i$, ve dolanım frekansının iki katıyla değişimlere yol açar.
* Yayın efemerisi, değişim hızları ve altı harmonik düzeltmesi olan bir Kepler yörüngesidir; geçerli olduğu aralıkta doğruluğu 1 ila 2 m'dir. GLONASS, Runge-Kutta yöntemiyle integre edilen bir durum vektörü gönderir.
* Uydu saati: polinom artı görelilik, $\Delta t_{\text{rel}} = F e\sqrt a\sin\mathcal E = -2\mathbf r\cdot\dot{\mathbf r}/c^2$, 15 m'ye kadar; tek frekanslar için bir de eksi grup gecikmesi.
* Gönderilme anı: $t_e = \tilde t_r-P/c-dt^s$. Alıcı saat hatası sadeleşir.
* Dünya'nın yolculuk süresindeki dönmesi uzaklığı 40 m'ye kadar değiştirir: $\delta\rho = \omega_e(x^sy_r-y^sx_r)/c$.
* Hassas yörüngeler kütle merkezine aittir; Dünya'nın dönmesi giderildikten sonra, pencerenin ortasında, yaklaşık 10. dereceden bir polinomla enterpole edilir. Saatler yakın değerler arasında doğrusal olarak enterpole edilir.

## Alıştırmalar

**7.1** Galileo yörüngelerinin büyük yarı ekseni 29 600 km'dir. Periyodu, saat başına derece olarak ortalama hareketi ve hızı hesaplayın. 17 dolanım 10 yıldız günü sürüyorsa yer izi kaç gün sonra yinelenir?

**7.2** Bir yörünge için $a$ = 26 560 km, $e$ = 0.02, $M$ = 90°'dir. Kepler denklemini hesap makinesiyle, değişim $10^{-6}$ rad'ın altına inene kadar basit iterasyonla çözün. $\nu$ ve $r$'yi hesaplayın.

**7.3** (7.10)'un (7.9)'dan çıktığını gösterin ve $\mathbf r\cdot\dot{\mathbf r} = na^2e\sin\mathcal E$ eşitliğini (7.9) ve (7.14)'ten türetin.

**7.4** (Bilgisayar.) G05'in referans zamanından iki saat sonraki konumunu bir $GM = 3.986005\times10^{14}$ ile, bir de $3.986004418\times10^{14}$ m³/s² ile hesaplayın. Fark ne kadar büyük ve hangi yöndedir? Sonucu önceden $\delta n/n = \tfrac12\delta GM/GM$ bağıntısından tahmin edin.

**7.5** Ekvatorda 0 boylamındaki bir alıcı için, ufukta doğuda, batıda ve kuzeyde bulunan birer uydunun Sagnac düzeltmesini hesaplayın. $R$ = 6378 km ve $a$ = 26 560 km alın.

**7.6** Merkez denkleminin ilk terimini, $\nu\approx M+2e\sin M$, (7.5)'ten ve $h = r^2\dot\nu$'nün sabit olmasından türetin. $e^2$'li terimleri ihmal edin.

**7.7** Dayanak noktaları 30 s aralıklı olan bir yörüngede doğrusal enterpolasyonun hatasını (7.41) ile tahmin edin. 1 mm'lik bir hata için hangi aralık gerekirdi?

**7.8** (Bilgisayar.) Bir uydunun hassas konumunu ve inersiyal hızını alın ve bunlardan $\mathbf h$, (7.4) ve (7.8) ile $a, e, i$ Kepler elemanlarını hesaplayın. Bunu birkaç epok için yapın ve yayınlanan elemanlarla karşılaştırın. Elemanlar neden sabit değil?

## Nerede kullanılıyor

* `pygnsslab.orbits.broadcast`: `solve_kepler` (7.13), `kepler_state` (7.22) ile (7.30) arası ve (7.33), en çok 60 s'lik adımlarla `glonass_state` (7.31), konumlar ve saatler için `BroadcastEphemeris.state`, `group_delays` (7.35) ve kayıt seçimi: GPS, QZSS ve NavIC için
  7500 s (GLONASS için 1500 s) içindeki en yakın kayıt, Galileo için 4 h'den, BeiDou için 2 h'den eski olmayan en yeni kayıt.
* `pygnsslab.orbits.precise.PreciseEphemeris`: SP3 yörüngelerinin, Dünya'nın dönmesi giderildikten sonra 11 dayanak noktasıyla enterpolasyonu (7.40), (7.42), saatlerin doğrusal enterpolasyonu (uzun boşluklarda yapılmaz), görelilik terimi (7.34).
* `pygnsslab.orbits.sunmoon`: düşük hassasiyetli serilerle Güneş ve Ay (7.44), (7.45).
* `pygnsslab.models.satellite.sagnac_rotate` (7.38).
* `pygnsslab.positioning.spp` ve `.ppp`: pseudorange'den gönderilme anı (7.36).
* `pygnsslab.io`: `read_rinex_nav` (referans zamanları GPS zamanına çevrilir), `read_sp3` (birkaç gün birleştirilir), `read_rinex_clk`.

Basitleştirmeler: yazılım eski (legacy) mesajların (LNAV, I/NAV ya da F/NAV, D1/D2) yörüngelerini ve saatlerini kullanır, daha yeni CNAV türlerininkileri kullanmaz; onlardan yalnızca grup gecikmelerini alır. GLONASS yörüngelerinin integrasyonu Ay ve Güneş ivmelerini mesajdan alır. Güneş ve Ay'ın
Dünya'ya bağlı çerçeveye döndürülmesinde yalnızca ortalama yıldız zamanı kullanılır.

## Okuma önerileri

* [Montenbruck ve Gill (2000)][montenbruck-gill-2000]: uydu yörüngelerinin ders kitabı; kuvvet modelleri, sayısal integrasyon ve Güneş ile Ay serileriyle.
* [IS-GPS-200][is-gps-200], [Galileo OS SIS ICD][galileo-icd], [BeiDou ICD][beidou-icd], [GLONASS ICD][glonass-icd]: özgün metinleriyle kullanıcı algoritmaları.
* [Kouba (2015)][kouba-2015]: IGS ürünlerinin, gerekli düzeltmelerle birlikte nasıl kullanılacağı.
* [Hilla (2016)][hilla-2016]: SP3 formatı.
* [Schenewerk (2003)][schenewerk-2003]: yörüngeler için enterpolasyon yöntemlerinin karşılaştırması.
* [Yunck (1996)][yunck-1996]: yörüngelerin ölçülerden nasıl belirlendiği.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: yörüngeler, saatler ve görelilik üzerine bölümler.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[dach-2026]: appendix-e-bibliography.md#dach-2026
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[hilla-2016]: appendix-e-bibliography.md#hilla-2016
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-gps-705]: appendix-e-bibliography.md#is-gps-705
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[montenbruck-gill-2000]: appendix-e-bibliography.md#montenbruck-gill-2000
[navic-icd]: appendix-e-bibliography.md#navic-icd
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[schenewerk-2003]: appendix-e-bibliography.md#schenewerk-2003
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[yunck-1996]: appendix-e-bibliography.md#yunck-1996
