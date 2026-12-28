# 21. Ağ RTK'sı

Hemen yanı başında bir referans istasyonu varsa alıcı, tam sayı ambiguity'lerini saniyeler içinde bulur ([18. bölüm](18-baselines.md)). İstasyon 50 km uzaktaysa bunun için uzun dakikalar gerekir. Öyleyse her 10 km'ye bir referans istasyonu mu kurmalı?
Hayır. Daha seyrek duran birkaç istasyon, *birlikte* işlenirse, kullanıcıya kendi bulunduğu yerde hataların ne olduğunu söyleyebilir. Bu bölüm bunun nasıl olduğunu anlatıyor: ağın ne ölçtüğünü, düzeltmelerinin nasıl enterpole edildiğini,
kullanıcıya nasıl ulaştığını ve bütün bu düşüncenin ne zaman işe yaramadığını.

Dayandığımız konular [18. bölümdeki](18-baselines.md) ikili farklar, [17. bölümdeki](17-integer-ambiguities.md) tam sayılar ve [10.](10-ionosphere.md) ile [9.](09-troposphere.md) bölümlerdeki iyonosfer ve troposferdir. En küçük kareler ise
[4. bölümden](04-least-squares.md) geliyor.

## 21.1 Bazın uzunluğu neden sınırlı

Baz, birbirine yakın iki alıcı aynı hataları gördüğü için işe yarar. Sinyaller aynı havadan geçer ve ölçülerin farkında havanın etkisi kalmaz. Alıcılar birbirinden uzaklaştıkça bu giderek daha az doğru olur. İkili farkta geriye kalanlar
*uzaklığa bağlı hatalardır* ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 26. bölüm):

| hata | ikili farktaki tipik büyüklüğü | frekansa bağlı mı |
|---|---|---|
| iyonosfer, sakin | km başına yaklaşık 1 ila 2 mm | evet |
| iyonosfer, etkin | km başına 5 ila 10 mm ve daha çok | evet |
| troposfer, modelden sonra | km başına milimetrenin onda birkaçı, yükseklik farkı varsa daha çok | hayır |
| 1 m'lik yörünge hatası | km başına 0.05 mm | hayır |

(Büyüklük mertebeleri.) Birinci gruba *dispersif*, ikincisine *dispersif olmayan* hatalar denir.

**Yörünge hatasını** 18. bölümde, (18.4) ile (18.6) arasında ele almıştık. Bir özelliği aşağıda gerekeceği için sonucu yineliyoruz. Hesapta kullanılan uydu konumu $\delta\mathbf r$ kadar yanlış olsun. Alıcıdan uyduya yönelen birim vektör
$\mathbf u$ ise, hesaplanan uzaklık $\mathbf u\cdot\delta\mathbf r$ kadar yanlış olur. $\mathbf b$ kadar ötedeki ikinci bir alıcı uyduyu biraz farklı bir doğrultuda görür. $\rho$ uydunun uzaklığı ise birim vektördeki değişim şöyledir:

```math
\mathbf u(\mathbf r+\mathbf b)-\mathbf u(\mathbf r)\approx-\frac{1}{\rho}\bigl(\mathbf b-(\mathbf u\cdot\mathbf b)\,\mathbf u\bigr) \tag{21.1}
```

($\mathbf b$'nin yalnızca $\mathbf u$'ya dik parçası doğrultuyu döndürür.) Bu yüzden iki hatanın farkı en çok şu kadardır:

```math
\frac{\lVert\mathbf b\rVert}{\rho}\,\lVert\delta\mathbf r\rVert \tag{21.2}
```

22 000 km'lik bir $\rho$ uzaklığında, 100 km'lik bir baz 1 m'lik yörünge hatasını 4.5 mm'ye çevirir. İki şeyi akılda tutmaya değer. Yörünge hatalarının bazlarda neredeyse hiç rolü yoktur. Ayrıca etkileri $\mathbf b$'ye *doğrusal* bağlıdır. Bunu
aşağıda kullanacağız.

**Sınır.** Tam sayıların çabuk bulunabilmesi için ikili farklar, doğru tam sayıya bir sonrakinden daha yakın olmalıdır. Birden çok uydu varken, dalga boyunun yaklaşık dörtte birini, yani L1'de 5 cm'yi aşan hatalar çözümü bozmaya başlar. Km başına
2 mm ile buna 25 km'de, km başına 5 mm ile daha 10 km'de ulaşılır.

Bir seçenek daha var: iyonosferi her uydu için bir bilinmeyen olarak kestirmek. O zaman uzunluğu hatanın büyüklüğü sınırlamaz. Ama eklenen bilinmeyenler modelin gücünün çoğunu alır götürür ve tam sayılar ayrılabilmeden önce geometrinin değişmesi
gerekir. Bu da zaman ister. pygnsslab ile Po Ovası'ndaki sabit istasyonlarda yapılan ölçümde ilk fix 35 km'de 12.8 dakika (medyan), 85 ile 100 km arasında 18 ila 22 dakika sonra geldi.

Ağ, sorunu kökünden ele alır. Hataları rover'da kestirmez; rover'ın çevresinde ölçer.

## 21.2 Düşünce

Bahçenizdeki sıcaklığı bilmek istiyorsunuz, ama termometreniz yok. Çevre köylerde hava gözlem istasyonları var. Batıdaki köy 20°, doğudaki 22° bildiriyorsa ve siz tam ortada oturuyorsanız, 21° dersiniz. Doğuda havanın neden daha sıcak olduğunu
bilmezsiniz. Yalnızca sıcaklığın arada düzgün değiştiğini varsayarsınız.

Ağ RTK'sı aynı şeyi uydu sinyallerinin hatalarıyla yapar ([Wübbena vd., 2001][wubbena-2001]). Köylerin yerinde koordinatları bilinen referans istasyonları, sıcaklığın yerinde her uydunun faz hatası vardır. İstasyonlardan biri, genellikle kullanıcıya en
yakın olanı, *master* (ana istasyon) seçilir. Ötekilere *yardımcı istasyon* (auxiliary station) denir ([Euler vd., 2001][euler-2001]). Üç adım vardır:

1. Ağ, master'dan yardımcı istasyonlara giden bazların hatalarını belirler.
2. Hatalar rover'ın konumuna enterpole edilir.
3. Rover bu düzeltmelerle master'a bir baz çözer. Onun için bu baz, birkaç metrelik bir baz gibi davranır.

## 21.3 Ağ ne ölçer

$m$ master, $a$ bir yardımcı istasyon olsun. $s$ uydusu ve $j$ frekansı için fazların farkı şöyledir ([18. bölüm](18-baselines.md)):

```math
\Delta L^s_{a,j} = \Delta\rho^s_a + c\,\Delta dt_a + \lambda_j\Delta N^s_{a,j} + \underbrace{\Delta T^s_a - \mu_j\Delta I^s_a + \Delta o^s_a}_{e^s_{a,j}} \tag{21.3}
```

$\Delta$, $a$ istasyonu eksi master demektir. $\Delta o$ yörünge hatasının etkisidir; gürültüyü ve alıcı bias'larını şimdilik yazmıyoruz. Aradığımız, uzaklığa bağlı parçaların toplamı olan $e^s_{a,j}$'dir.

İki istasyonun da koordinatları bilinir. Bu yüzden $\Delta\rho$'yu hesaplayıp çıkarabiliriz:

```math
\Delta L^s_{a,j}-\Delta\rho^s_a = e^s_{a,j}+\lambda_j\Delta N^s_{a,j}+c\,\Delta dt_a \tag{21.4}
```

Yolumuzda hâlâ iki bilinmeyen var: tam sayı ve saat.

### Tam sayılar

Referans istasyonları arasındaki ambiguity'ler çözülmelidir. Ağın rover'a göre büyük bir üstünlüğü vardır: koordinatlarını bilir. Kestirilecek konum yoktur ve her uydu neredeyse tek başına ele alınabilir. İki frekansla, PPP'deki gibi
([19. bölüm](19-ppp-ar.md)) iki adımda ilerlenebilir:

* **Wide-lane** $\phi_1-\phi_2$'nin ikili farkının dalga boyu 86 cm'dir. Bir desimetrelik iyonosfer hataları onu bozmaz. Yuvarlama $N_1-N_2$'yi verir.
* Bundan sonra **ionosphere-free kombinasyonda**, dalga boyu 10.7 cm olan $N_1$ ile troposfer ve yörünge hatalarından başka bir şey kalmaz. Bu hatalar yaklaşık 2 cm'nin altındaysa yuvarlama $N_1$'i verir.

Uygulamada ağ her baz için bir filtre çalıştırır; iyonosfer ve troposfer bilinmeyendir, koordinatlar sabit tutulur, tam sayılar da her zamanki gibi çözülür.

Bir kez bilinen tam sayı, sinyal kesilmediği sürece bilinir kalır. Bu yüzden ağ tam sayılarını *tutar*. Ama bunu ilk fırsatta yapmamalıdır. Bir istasyondaki yanlış tam sayı o istasyonun değerini bütün bir dalga boyu kaydırır; istasyonun ağırlığı $w$ ise
rover'ın düzeltmesi $w\lambda_1$ kadar yanlış olur. $w=0.4$ için bu 8 cm eder. Dikkatli bir kural, bir tam sayıyı ancak birkaç epok, diyelim on epok, aynı sonucu verdikten ve hiçbiri başka bir sonuç vermedikten sonra kabul etmektir.

### Ortak ambiguity düzeyinde

Tam sayıları hiç hesaba katmasak olmaz mı? Rover'ın zaten kendi bilinmeyen tam sayıları var; bir tane daha eklenmesi zarar vermemeli. Bu çekici bir düşüncedir ve yanlıştır. $a$ istasyonu, bilinmeyen bir $M_a$ tam sayısıyla
$e^s_a+\lambda M_a$ göndersin. $w_a$ ağırlıklarıyla enterpolasyondan sonra rover şu ek terimi bulur:

```math
\lambda\sum_a w_aM_a \tag{21.5}
```

Ağırlığı 1 olan *tek* bir istasyon olsaydı bu, tam sayıda çevrim olur ve rover'ın kendi ambiguity'sinin içinde kaybolurdu. Birden çok istasyon ve kesirli ağırlıklarla ise artık tam sayı değildir. Rover'ın tam sayıları bozulur. Bu yüzden bütün
istasyonlar her uydu için aynı tam sayı sayımına, master'ınkine, dayanmalıdır. Buna düzeltmeler *ortak ambiguity düzeyindedir* (on a common ambiguity level) denir ([Euler vd., 2001][euler-2001]).

### Saat ve pivot uydu

Tam sayılar giderilince $a$ istasyonunun değeri şudur:

```math
v^s_a=e^s_a+\kappa_a \tag{21.6}
```

Burada $\kappa_a$, bütün uydular için aynı olan her şeyi toplar: saat farkını, alıcı bias'larını ve referans uydunun tam sayısını. $\kappa_a$ rover'ı rahatsız eder mi? Enterpolasyondan sonra rover şunu alır:

```math
\sum_aw_av_a^s=\sum_aw_ae^s_a+\sum_aw_a\kappa_a \tag{21.7}
```

Son toplam bütün uydular için aynıdır ve rover'ın saatinin içinde gizlenir, **yeter ki bütün uydular için aynı istasyonlar aynı ağırlıklarla kullanılsın.** Gerçekte bir istasyonda bir uydu eksik olabilir. Bu uydu için ağırlıklar farklıdır, toplam başka bir
değer alır ve düzeltme aradaki fark kadar yanlış olur; bu da metreleri bulabilir.

Çaresi, her istasyonun değerlerini bütün istasyonlarda bulunan tek bir $p$ uydusuna, *pivot uyduya* göre yazmaktır:

```math
r^s_a=v^s_a-v^p_a=e^s_a-e^p_a \tag{21.8}
```

Böylece $\kappa_a$, daha hiçbir şey enterpole edilmeden ortadan kalkar. Ne yitirdik? $\sum w_ae_a^p$ parçası yine bütün uydular için ortaktır ve rover'ın saatine geçer. $r^s_a$'lar, master'dan $a$'ya giden bazın ikili fark hatalarıdır. Master'ın kendisi için
tanım gereği sıfırdırlar.

## 21.4 Enterpolasyonun üç yolu

Bir uydu ve bir frekans için yardımcı istasyonların $r_a$ değerleri elimizde; master'daki değer sıfır. Rover'daki değeri arıyoruz. $\mathbf x_a$, $a$ istasyonunun master'a göre yatay konumu (doğu ve kuzey), $\mathbf x_u$ da rover'ınki olsun. Hataların
konumla *doğrusal* değiştiğini varsayıyoruz:

```math
e(\mathbf x)=g_Ex_E+g_Nx_N=\mathbf g\cdot\mathbf x \tag{21.9}
```

Yörünge hataları için bu, (21.1)'e göre doğrudur. Atmosfer için bir varsayımdır; ne kadar iyi olduğunu 21.5 kısmında soracağız. Akla yatkın her yöntem, değerlerin ağırlıklı bir toplamını verir: $\hat e_u=\sum_aw_ar_a$. Yöntemler ağırlıklarda ayrılır.

### Doğrusal kombinasyon

Master'ı $\mathbf x_0=\mathbf 0$ ve $r_0=0$ ile 0 numaralı istasyon sayalım ve bütün istasyonlar için $\alpha_0,\alpha_1,\dots,\alpha_n$ ağırlıklarını arayalım. Koşulları [Han ve Rizos (1996)][han-rizos-1996] ortaya koydu:

```math
\sum_{i=0}^n\alpha_i=1,\qquad \sum_{i=0}^n\alpha_i\mathbf x_i=\mathbf x_u,\qquad \sum_{i=0}^n\alpha_i^2=\min \tag{21.10}
```

Birinci koşul: her yerde aynı olan bir hata değişmeden aktarılmalıdır. İkincisi: doğrusal büyüyen bir hata doğru aktarılmalıdır. Gerçekten de $e=c_0+\mathbf g\cdot\mathbf x$ için iki koşul şunu verir:

```math
\sum_i\alpha_ie(\mathbf x_i)=c_0\sum_i\alpha_i+\mathbf g\cdot\sum_i\alpha_i\mathbf x_i=c_0+\mathbf g\cdot\mathbf x_u=e(\mathbf x_u) \tag{21.11}
```

Üçüncü koşul gürültüyü olabildiğince küçültür, çünkü aynı bağımsız $\sigma$ gürültüsüne sahip $n+1$ istasyonun birleşiminde standart sapma $\sigma\sqrt{\sum\alpha_i^2}$ olur.

Bunlar $n+1$ bilinmeyen için üç doğrusal denklemdir. $\mathbf B\boldsymbol\alpha=\mathbf b$ biçiminde yazalım:

```math
\mathbf B=\begin{pmatrix}1&1&\cdots&1\\x_{E,0}&x_{E,1}&\cdots&x_{E,n}\\x_{N,0}&x_{N,1}&\cdots&x_{N,n}\end{pmatrix},\qquad
\mathbf b=\begin{pmatrix}1\\x_{E,u}\\x_{N,u}\end{pmatrix} \tag{21.12}
```

Bu koşul altında $\boldsymbol\alpha^\top\boldsymbol\alpha$'yı Lagrange çarpanlarıyla ([ek A](appendix-a-mathematics.md)) en küçük yapıyoruz. $\boldsymbol\alpha^\top\boldsymbol\alpha-2\mathbf k^\top(\mathbf B\boldsymbol\alpha-\mathbf b)$ fonksiyonunun türevi
$\boldsymbol\alpha=\mathbf B^\top\mathbf k$ için sıfırdır. Bunu koşulda yerine koyunca $\mathbf B\mathbf B^\top\mathbf k=\mathbf b$ olur. Buradan:

```math
\boldsymbol\alpha=\mathbf B^\top(\mathbf B\mathbf B^\top)^{-1}\mathbf b \tag{21.13}
```

Düzeltme $\hat e_u=\sum_{a\ge1}\alpha_ar_a$'dır. Master'ın değeri sıfır olduğu için $\alpha_0$ ağırlığı burada görünmez, ama kaybolmuş değildir: $\alpha_0=1-\sum_{a\ge1}\alpha_a$.

(21.13)'e bakmanın ikinci bir yolu daha var. Master'daki sıfır da içinde olmak üzere *bütün* istasyonların değerlerine en küçük karelerle bir $c_0+\mathbf g\cdot\mathbf x$ düzlemi uydurun ve rover'daki değerini okuyun. Tasarım matrisi $\mathbf B^\top$'dir; bu yüzden çözüm
$(\mathbf B\mathbf B^\top)^{-1}\mathbf B\mathbf r$, rover'daki değeri ise şudur:

```math
\mathbf b^\top(\mathbf B\mathbf B^\top)^{-1}\mathbf B\,\mathbf r=\boldsymbol\alpha^\top\mathbf r \tag{21.14}
```

Aynı ağırlıklar çıktı. **En küçük normlu doğrusal kombinasyon, master'daki sıfırdan geçmesi gerekmeyen bir en küçük kareler düzlemidir.**

### Master'dan geçen düzlem

Düzlemin master'da sıfır olması da istenebilir, çünkü master'a göre hatalar orada sıfırdır. O zaman yalnızca iki bilinmeyen, $\mathbf g$ gradyanları kalır. Satırları yardımcı istasyonların $\mathbf x_a^\top$ konumları olan $\mathbf X$ matrisiyle çözüm şöyledir:

```math
\hat{\mathbf g}=(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf r \tag{21.15}
```

Rover'ın düzeltmesi de şudur:

```math
\hat e_u=\mathbf x_u\cdot\hat{\mathbf g}=\mathbf w^\top\mathbf r,\qquad \mathbf w^\top=\mathbf x_u^\top(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top \tag{21.16}
```

Her uydunun bu iki gradyanına *alan düzeltme parametreleri* (area correction parameters) ya da Almanca *Flächenkorrekturparameter* sözcüğünden FKP denir ([Wübbena vd., 2001][wubbena-2001]).

### Üçgen

En basit yöntem yalnızca master'ı ve onunla birlikte rover'ın çevresinde bir üçgen oluşturan iki yardımcı istasyonu, $a$ ve $b$'yi kullanır. Üç nokta bir düzlemi dengelemeye gerek kalmadan belirler. Rover'ın konumunu iki kenarın birleşimi olarak yazıyoruz:

```math
w_a\mathbf x_a+w_b\mathbf x_b=\mathbf x_u,\qquad \hat e_u=w_ar_a+w_br_b \tag{21.17}
```

İki denklem, iki bilinmeyen. Rover, ancak ve ancak $w_a\ge0$, $w_b\ge0$ ve $w_a+w_b\le1$ ise üçgenin içindedir. Rover'ı birden çok üçgen içeriyorsa en küçüğü alınır. *Master-auxiliary concept* (MAC) düzeltmeleri burada böyle kullanılıyor ([Euler vd., 2001][euler-2001]).

### Üç istasyonda hepsi aynıdır

**Önerme.** Ağ, master ve onunla aynı doğru üzerinde olmayan iki yardımcı istasyondan oluşuyorsa üç yöntem de aynı düzeltmeyi verir.

*Kanıt.* Bu durumda (21.12)'deki $\mathbf B$ bir kare matristir ve üç nokta bir üçgen oluşturduğu için tersi vardır. (21.10)'daki iki koşulun tam bir çözümü olur, geriye en küçük yapılacak bir şey kalmaz. $\mathbf x_0=\mathbf0$ ile ikinci koşul
$\alpha_a\mathbf x_a+\alpha_b\mathbf x_b=\mathbf x_u$'dur. Bu, (21.17)'nin kendisidir. (21.16)'daki $\mathbf X$ de tersi olan bir kare matristir; bu yüzden
$(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top=\mathbf X^{-1}\mathbf X^{-\top}\mathbf X^\top=\mathbf X^{-1}$, dolayısıyla $\mathbf w^\top\mathbf X=\mathbf x_u^\top$ olur; bu da yine (21.17)'dir. $\blacksquare$

Daha çok istasyon olunca yöntemler ayrılır. Bir master, üç yardımcı istasyon ve bir rover ile bir örnek:

```python
import numpy as np

stations = np.array([[0.0, 0.0], [-20.0, 45.0], [48.0, 22.0], [30.0, -40.0]])    # master, A, B, C: east, north [km]
rover = np.array([18.0, 14.0])

def linear_combination(aux, u):
    """(21.13): weights of the auxiliary stations; the master has the rest."""
    B = np.vstack([np.ones(len(aux) + 1), np.vstack([[0.0, 0.0], aux]).T])
    return (B.T @ np.linalg.solve(B @ B.T, [1.0, u[0], u[1]]))[1:]

def plane(aux, u):
    """(21.16): plane through the master."""
    return u @ np.linalg.solve(aux.T @ aux, aux.T)

def triangle(aux, u):
    """(21.17): the smallest triangle master - auxiliary - auxiliary around u."""
    best, size = None, np.inf
    for i in range(len(aux)):
        for j in range(i + 1, len(aux)):
            w = np.linalg.solve(aux[[i, j]].T, u)
            s = max(np.hypot(*aux[i]), np.hypot(*aux[j]), np.hypot(*(aux[i] - aux[j])))
            if w.min() >= 0 and w.sum() <= 1 and s < size:
                best, size = np.zeros(len(aux)), s
                best[[i, j]] = w
    return best

aux = stations[1:]
weights = {"nothing": np.zeros(3), "linear combination": linear_combination(aux, rover),
           "plane": plane(aux, rover), "triangle": triangle(aux, rover)}
for name, w in weights.items():
    master = 1 - w.sum()
    print(f"{name:19s} master {master:5.3f}   A, B, C {np.round(w, 3)}   noise {np.sqrt(master ** 2 + w @ w):.2f}")
```

```text
nothing             master 1.000   A, B, C [0. 0. 0.]   noise 1.00
linear combination  master 0.191   A, B, C [0.264 0.386 0.159]   noise 0.53
plane               master 0.489   A, B, C [ 0.098  0.421 -0.008]   noise 0.65
triangle            master 0.475   A, B, C [0.106 0.419 0.   ]   noise 0.64
```

Üçgen için koşulları elle denetleyin: $0.106\cdot(-20)+0.419\cdot48=18.0$ ve $0.106\cdot45+0.419\cdot22=14.0$. Doğrusal kombinasyon ağırlıkları bütün istasyonlara yayar. Gürültüsü, olması gerektiği gibi, en küçüktür. Düzlem neredeyse bütün ağırlığı master'a ve B'ye,
yani rover'ın aralarında bulunduğu iki istasyona verir. Gerçekte hangisinin daha iyi olduğu neyin baskın olduğuna bağlıdır: istasyonların gürültüsü mü, iyonosferin düzensizliği mi? Buna geri döneceğiz.

![Dört referans istasyonu ve bir rover; üç enterpolasyon yönteminin ağırlıkları](figures/ch21-weights.svg)

*Örnekteki ağ. Her dairenin alanı istasyonun ağırlığıdır. Üç yardımcı istasyonda yöntemler, ağırlığı ne kadar yaydıklarında ayrılır.*

## 21.5 Enterpolasyon ne kadar iyi?

### İçeride

Konuma doğrusal bağlı hatalar için enterpolasyon kesindir. Gerçek iyonosfer doğrusal değildir. Hata ne kadar büyük olur? Önce tek bir doğrultuyu, üzerinde aralarındaki uzaklık $D$ olan iki istasyon bulunan bir çizgiyi ele alalım. Hatanın eğriliği $q$ olsun; hata o zaman
$\frac12qx^2$ artı doğrusal bir parçadır. Doğrusal parça tam olarak enterpole edilir. Karesel parçanın $x=0$ ve $x=D$'deki değerlerinden geçen doğru $\frac12qDx$'tir. Doğru ile eğri arasındaki fark şöyledir:

```math
\hat e(x)-e(x)=\tfrac12q\,x(D-x),\qquad \max=\tfrac18qD^2 \ \text{, yeri } x=\tfrac D2 \tag{21.18}
```

Düzlemde, bütün doğrultularda aynı olan bir eğrilik için aynı derecede basit bir sonuç vardır. $\mathbf c$, üç istasyondan geçen çemberin merkezi, $R$ de yarıçapı olsun. O zaman:

```math
\hat e(\mathbf x)-e(\mathbf x)=\tfrac12q\left(R^2-\lVert\mathbf x-\mathbf c\rVert^2\right) \tag{21.19}
```

*Kanıt.* $\frac12q(\lVert\mathbf x-\mathbf c\rVert^2-R^2)$ fonksiyonu üç istasyonun hepsinde sıfırdır. $\frac12q\lVert\mathbf x\rVert^2$'den farkı, $\mathbf x$'in yalnızca doğrusal bir fonksiyonudur; o da kesin enterpole edilir. Demek ki bu fonksiyon, hata alanının tam olarak enterpolasyonun göremediği parçasıdır ve
ters işaretle eksik kalır. $\blacksquare$

İki formül de aynı şeyi söyler: **hata, istasyon aralığının karesiyle büyür.** Yarı uzaklık, dörtte bir hata demektir. Bir örnek: iyonosferde ilerleyen, genliği (L1'de) $A=5$ cm ve boyu $\Lambda_w=200$ km olan bir dalganın en büyük eğriliği
$A(2\pi/\Lambda_w)^2=4.9\times10^{-5}$ m/km²'dir. (21.18) 100 km aralıklı istasyonlarla ortada 6 cm, 50 km ile 1.5 cm verir. Birincisi L1'de ambiguity çözümü için fazladır, ikincisi kabul edilebilir.

### Dışarıda

Rover ağın dışındaysa ne olur? Formüller yine bir yanıt verir. Ama gürültüye bir bakın. Aralarındaki uzaklık $D$ olan iki istasyon ve $x=tD$'deki rover için ağırlıklar $1-t$ ve $t$'dir; düzeltmenin varyansı şudur:

```math
\sigma^2\left((1-t)^2+t^2\right) \tag{21.20}
```

Bu, ortada $0.5\sigma^2$, $t=1.5$'te $2.5\sigma^2$, $t=2$'de $5\sigma^2$'dir. Enterpolasyon hatasının (21.18) da artık bir sınırı yoktur: $t=2$'de $-qD^2$'dir, yani içerideki en büyük hatanın sekiz katıdır, ve büyümeyi sürdürür. Enterpolasyon, rover'ın çevresinden gelen
bilgiyi kullanır. Ekstrapolasyon ise tahmin yürütmektir: ötede ne olduğunu kimse ölçmemiştir. Bu yüzden dikkatli bir sistem, ağın dışında düzeltme vermeyi reddeder.

![Referans istasyonları arasında dalgalı bir iyonosferin doğrusal enterpolasyonu](figures/ch21-interpolation.svg)

*Bir çizgi boyunca simüle edilmiş iyonosfer hatası (mavi) ve ağın bundan çıkardığı. 50 km'de bir istasyonla (noktalar) aradaki doğrular eğriyi izler, 100 km aralıklı istasyonlarla (kareler) eğriyi santimetrelerce ıskalar. Son istasyonun ötesinde ekstrapolasyon yolunu şaşırır.*

## 21.6 İki frekans: iki tür hata

Şimdiye kadar her frekansı ayrı ele aldık. Oysa iki frekanstaki hatalar birbiriyle ilişkilidir. (21.3)'e göre $r_1=n-I$ ve $r_2=n-\mu_2I$'dır; burada $n=\Delta T+\Delta o$ dispersif olmayan parça, $I$ ise birinci frekanstaki iyonosfer gecikmesidir (hepsi ikili fark
olarak). İkisi için çözelim:

```math
I=\frac{r_1-r_2}{\mu_2-1},\qquad n=r_1+I \tag{21.21}
```

Bu, [8. bölümdeki](08-observation-equations.md) geometry-free ve ionosphere-free kombinasyonların başka bir biçimidir. Bu ayırma üç işe yarar.

* **Kod.** Rover'a kod için de düzeltme gerekir; kodda iyonosferin işareti terstir: $n+I$ ve $n+\mu_2I$. İstasyonların kodları da enterpole edilebilirdi, ama onların gürültüsü yüz kat daha büyüktür. Fazlar kod düzeltmelerini bedavaya verir.
* **Farklı hızlar.** İyonosfer saniyeler içinde değişebilir, troposfer ve yörüngeler yavaş değişir. Bir servis dispersif parçayı sık, dispersif olmayan parçayı seyrek gönderebilir ([Euler vd., 2001][euler-2001]).
* **Farklı modeller.** İki parçanın uzaydaki dağılımı farklıdır. Farklı yollarla enterpole edilebilirler ya da rover onlara farklı belirsizlikler verebilir.

## 21.7 Düzeltmeler rover'a nasıl ulaşır

Enterpolasyon hesap merkezinde de yapılabilir, kullanıcının alıcısında da. Yerleşmiş üç yolu birbirinden ayıran budur, başka da pek bir şey yoktur:

| | rover ne gönderir | rover ne alır | kim enterpole eder |
|---|---|---|---|
| **VRS**, sanal referans istasyonu (virtual reference station) | yaklaşık konumunu | hemen yanındaki bir istasyonun ölçülerini | merkez |
| **FKP**, alan düzeltme parametreleri | hiçbir şey | master'ın ölçülerini, uydu başına iki gradyan | rover, (21.16) ile |
| **MAC**, master-auxiliary concept | hiçbir şey ya da konumunu | master'ın ölçülerini, yardımcı istasyonların düzeltmelerini | rover, herhangi bir yöntemle |

### Sanal istasyon

Kullanıcı için en rahatı VRS'tir, çünkü alıcısının ağlar hakkında hiçbir şey bilmesi gerekmez ([Landau vd., 2002][landau-2002]). Alıcı, var olmayan bir istasyonun verisini alır ve birkaç metrelik bir baz çözer. Böyle ölçüler nasıl üretilir?

Master $m$'nin fazını alalım ve şunu soralım: *aynı saate, aynı bias'lara ve aynı ambiguity'lere* sahip bir alıcı, sanal $v$ konumunda ne ölçerdi? Saat, bias'lar ve ambiguity'ler olduğu gibi kalır. Uzaklık, troposfer modeli ve uzaklığa bağlı hatalar değişir:

```math
L^s_{v,j}=L^s_{m,j}+\left(\rho^s_v-\rho^s_m\right)+\left(T^s_v-T^s_m\right)+\hat e^s_{v,j} \tag{21.22}
```

$\hat e_v$ enterpole edilen hatadır. Uzaklıkların farkı büyüktür. Master'dan sanal istasyona giden $\mathbf b$ vektörüyle şöyle yazılır:

```math
\rho_v=\sqrt{\rho_m^2-2\rho_m\,\mathbf u\cdot\mathbf b+\lVert\mathbf b\rVert^2}\approx\rho_m-\mathbf u\cdot\mathbf b+\frac{\lVert\mathbf b\rVert^2-(\mathbf u\cdot\mathbf b)^2}{2\rho_m} \tag{21.23}
```

$\lVert\mathbf b\rVert=35$ km için ikinci terim 35 km'ye ulaşır, üçüncüsü bile 28 m'dir. Demek ki seri kullanılmamalı, iki uzaklık da tam formülle hesaplanmalıdır. Buna gönderilme anları da dahildir: sinyalin $v$'ye gelişi 0.12 ms'ye kadar daha uzun sürer
ve uydu bu sürede yarım metre ilerler ([7. bölüm](07-orbits.md)). Troposfer bir modelle ele alınır, çünkü istasyonun yüksekliğine bağlıdır ve yatay bir enterpolasyon yüksekliği bilmez. Ağ düzeltmeleri yalnızca modelden geriye kalanı içerir.

Sanal istasyonun tam sayı ambiguity'leri master'ınkilerdir. Rover'ın, tam sayılarını başka herhangi bir bazdaki gibi çözebilmesi bundandır.

FKP ve MAC'ta rover, master'ın ölçülerini düzeltir, $L_m+\hat e_u$, ve master'a giden, hataları giderilmiş uzun bazı işler. Bütün yöntemler aynı ağırlıkları kullanırsa sonuç da aynı olur: (21.22)'nin geometrik parçası tam olarak bilinir ve rover onu çıkarınca yeniden yok olur.

### Rover ne görür

Rover, kendi fazı ile düzeltilmiş base'in fazı arasındaki farkı oluşturur:

```math
\Delta L^s_{u,j}=\Delta\rho^s_u+c\,\Delta dt_u+\lambda_j\Delta N^s_{u,j}+\left(e^s_{u,j}-\hat e^s_{u,j}\right) \tag{21.24}
```

Parantez, 21.5 kısmındaki enterpolasyon hatasıdır. Master'a olan uzaklığa değil, ağın istasyon aralığına ve iyonosferin durumuna bağlıdır. Rover bunu bilmelidir. Bazlarda alışılmış olan "iyonosfer belirsizliği = km başına birkaç mm çarpı uzunluk" kuralı burada yanlıştır. Sanal
istasyon için sıfır verirdi ve rover kendine çok fazla güvenirdi. FKP'deki master için birkaç santimetre verirdi ve düzeltmeler boşa atılmış olurdu. Doğru ayar, iyonosfer için sabit bir belirsizlik, örneğin 2 cm, ve troposfer için ek bilinmeyen kullanmamaktır.

## 21.8 Eksiksiz bir örnek

Şimdi bütün zinciri simüle ediyoruz: dört istasyon ve bir rover, dokuz uydu, iki frekans. İyonosfer, km başına 1 mm'lik bir eğim ile 250 km boyunda bir dalgadan oluşuyor. Troposferin ve yörüngelerin de hataları var. Bütün alıcıların kendi saatleri ve rastgele tam sayıları var. Ağ
koordinatlarını biliyor, tam sayılarını bilmiyor. Onları 21.3 kısmında anlatıldığı gibi yuvarlamayla, önce wide-lane'den, sonra ionosphere-free kombinasyondan buluyor.

```python
c = 299792458.0
f = np.array([1575.42e6, 1227.60e6])
lam, mu = c / f, (f[0] / f) ** 2
sites = np.vstack([stations, rover])

def errors(rng, wave, n=9):
    """Directions of n satellites and their distance-dependent errors [m] at all sites on L1 and L2."""
    az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(20, 80, n))
    e = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
    pierce = sites[:, None] + 350 * e[:, :2] / e[:, 2:]                         # points in the ionosphere, 350 km high
    towards, phase = rng.uniform(0, 2 * np.pi, 2)
    along = pierce @ [np.sin(towards), np.cos(towards)]
    iono = 3 + 0.001 * along + wave * np.sin(2 * np.pi * along / 250 + phase)
    iono = iono / np.sqrt(1 - (np.cos(el) / 1.055) ** 2)                        # longer way at low elevation
    zenith = sites @ rng.normal(0, 1e-4, 2) + rng.normal(0, 0.002, len(sites))  # troposphere: 0.1 mm/km, 2 mm local
    orbit = sites @ rng.normal(0, 1.0, (2, n)) / 22000                          # orbit errors of 1 m
    return e, (zenith[:, None] / np.sin(el) + orbit)[..., None] - mu * iono[..., None]

def epoch(rng, wave):
    e, true_error = errors(rng, wave)
    N = rng.integers(-10**6, 10**6, true_error.shape)
    clock = rng.normal(0, 1000, (len(sites), 1, 1))
    y = true_error + clock + lam * N + rng.normal(0, 0.002, true_error.shape)   # phase minus computed geometry
    dd = (y - y[0])[:, 1:] - (y - y[0])[:, :1]                                  # minus master, minus pivot satellite
    a = dd[1:4]                                                                 # the auxiliary stations
    wide = np.round(a[..., 0] / lam[0] - a[..., 1] / lam[1])
    free = (f[0] ** 2 * a[..., 0] - f[1] ** 2 * a[..., 1]) / (f[0] ** 2 - f[1] ** 2)
    N1 = np.round((free - c * f[1] / (f[0] ** 2 - f[1] ** 2) * wide) / (c / f.sum()))
    fixed = np.stack([N1, N1 - wide], axis=-1)
    true_N = (N - N[0])[:, 1:] - (N - N[0])[:, :1]
    return e, a - lam * fixed, dd[4] - lam * true_N[4], np.array_equal(fixed, true_N[1:4])

e, corrections, own, right = epoch(np.random.default_rng(1), 0.06)
print("integers of the network right:", right)
print("L1, all satellites against the first one [mm]")
for name, r in zip("ABC", corrections):
    print(f"  measured at station {name}     ", np.round(1e3 * r[:, 0]).astype(int))
print("  true error at the rover  ", np.round(1e3 * own[:, 0]).astype(int))
for name in ("linear combination", "plane", "triangle"):
    print(f"  {name:25s}", np.round(1e3 * weights[name] @ corrections[..., 0]).astype(int))
```

```text
integers of the network right: True
L1, all satellites against the first one [mm]
  measured at station A      [-31 -28 -25 -37 -40 -34 -10 -41]
  measured at station B      [235 241 208 146 195 271  26 267]
  measured at station C      [ 85  82  71  77  93 101  15 107]
  true error at the rover   [ 96  99  80  85 104 120  12 130]
  linear combination        [ 96  98  85  59  79 112  10 109]
  plane                     [ 95  98  85  57  77 110  10 108]
  triangle                  [ 95  98  85  57  77 110  10 108]
```

Son üç satırı hemen üstlerindeki satırla karşılaştırın. (Neredeyse bütün değerlerin büyük ve aynı işaretli olmasının nedeni, her yerde çıkarılan birinci uydunun hatasının rastlantıyla büyük çıkmasıdır.) Düzeltme olmasaydı rover'da yarım dalga boyu kadar hata olurdu. Düzeltmelerle en kötü
durumda 2 ila 3 cm kalıyor.

Şimdi her seferinde yeni uydular ve yeni bir dalga ile böyle 300 epok: bir kez sakin, bir kez etkin iyonosfer için (dalganın genliği 5 ve 60 mm). Her yöntem için hataların ne kadarının kaldığını, *bütün* ikili farkların ne sıklıkta bir çevrimin dörtte birinin içinde kaldığını ve tam
sayılar doğruyken yatay konum hatasının ne kadar olduğunu hesaplıyoruz.

```python
for label, wave in (("quiet", 0.005), ("active", 0.06)):
    rng = np.random.default_rng(21)
    left, position, right = {k: [] for k in weights}, {k: [] for k in weights}, 0
    for _ in range(300):
        e, corrections, own, ok = epoch(rng, wave)
        right += ok
        A = e[0] - e[1:]                                     # double differences: change with the position
        W = np.linalg.inv(np.eye(8) + 1)                     # they share the first satellite
        for name, w in weights.items():
            v = own[:, 0] - w @ corrections[..., 0]
            left[name].append(v)
            position[name].append(np.linalg.solve(A.T @ W @ A, A.T @ W @ v))
    print(f"{label} ionosphere: integers of the network right in {right} of 300 epochs")
    for name in weights:
        v, p = np.array(left[name]), np.array(position[name])
        print(f"  {name:19s} 95 % of the errors below {1e3 * np.quantile(np.abs(v), 0.95):2.0f} mm, all below 1/4 cycle: "
              f"{np.mean(np.abs(v).max(axis=1) < lam[0] / 4):4.0%}, position {1e3 * np.median(np.hypot(p[:, 0], p[:, 1])):4.1f} mm")
```

```text
quiet ionosphere: integers of the network right in 300 of 300 epochs
  nothing             95 % of the errors below 22 mm, all below 1/4 cycle: 100%, position  4.5 mm
  linear combination  95 % of the errors below  8 mm, all below 1/4 cycle: 100%, position  2.8 mm
  plane               95 % of the errors below  8 mm, all below 1/4 cycle: 100%, position  2.9 mm
  triangle            95 % of the errors below  8 mm, all below 1/4 cycle: 100%, position  2.9 mm
active ionosphere: integers of the network right in 300 of 300 epochs
  nothing             95 % of the errors below 75 mm, all below 1/4 cycle:  49%, position 24.2 mm
  linear combination  95 % of the errors below 41 mm, all below 1/4 cycle:  89%, position 16.1 mm
  plane               95 % of the errors below 26 mm, all below 1/4 cycle: 100%, position  8.9 mm
  triangle            95 % of the errors below 26 mm, all below 1/4 cycle: 100%, position  9.3 mm
```

Sakin koşullarda her yöntem geriye yalnızca gürültüyü bırakıyor. Tam sayılar düzeltme olmadan da bulunurdu; düzeltmeler bu durumda konumu iyileştiriyor. Etkin koşullarda düzeltmesiz baz, epokların yarısında başarısız oluyor. Düzeltmelerle epokların neredeyse tümü kullanılabilir hale geliyor.

Düzlem ve üçgen burada doğrusal kombinasyondan daha iyi. Rover, master ile B istasyonu arasındaki çizginin yakınında ve iki yöntem de bilgisini oradan alıyor. Doğrusal kombinasyon uzaktaki A ve C istasyonlarına da kulak veriyor; oralarda dalganın fazı başkadır. Gürültüsü en küçük olan odur, ama burada sorun
gürültü değil. Bu bir yasa değildir; başka konumlarda ve ağın başka biçimlerinde sonuç farklı olabilir.

![Sakin ve etkin iyonosferde kalan hataların dağılımı](figures/ch21-remaining.svg)

*Örnekteki simüle edilmiş ağ: hatası, yatay eksendeki değerin altında kalan ikili farkların oranı. Kesikli çizgi L1 dalga boyunun dörtte biridir.*

## 21.9 Ölçülen sonuçlar

Yöntem, pygnsslab ile Po Ovası'ndaki yedi sabit istasyonda sınandı: bir master ve ondan 23 ila 136 km uzaktaki altı yardımcı istasyon (studies/po_valley_rtk_ppp/README.md). Master'dan 35 km uzaktaki sekizinci bir istasyon rover rolünü oynadı. Güneş etkinliğinin yüksek olduğu Kasım 2025'ten üç gün, her biri
hiçbir ön bilgi olmadan başlatılan ikişer saatlik 36 oturuma bölündü. Rover ayrıca bir ağ istasyonuymuş gibi de işlendi; bu yüzden gerçek hataları biliniyor.

**Düzeltmeler.** Rover'da L1 fazının hatası, bütün epoklar ve uydular:

| | medyan | %95 |
|---|---:|---:|
| düzeltme yok | 1.2 cm | 8.7 cm |
| doğrusal kombinasyon (VRS) | 0.8 cm | 6.6 cm |
| düzlem (FKP) | 0.6 cm | 4.9 cm |
| üçgen (MAC) | 0.7 cm | 5.8 cm |

Ağ, tipik hatayı üçte bir ile yarı arasında azaltıyor. Büyük hataları ise yalnızca %25 ile 45 arasında azaltıyor. Bu istasyon aralığında iyonosfer, istasyonlar arasında çoğu zaman doğrusal değildir.

**Rover.**

| çözüm | ilk fix, medyan | kalıcı yakınsama, medyan | 2 saat içinde hiç yakınsamayan | yanlış fix'ler |
|---|---:|---:|---:|---:|
| baz, 35 km | 12.8 min | 12.0 min | %0 | %0 |
| ağ, doğrusal kombinasyon (VRS) | 3.0 min | 21.5 min | %8 | %2.6 |
| ağ, düzlem (FKP) | 2.5 min | 4.5 min | %8 | %2.1 |
| ağ, üçgen (MAC) | 5.5 min | 9.0 min | %3 | %2.3 |
| tam sayılı PPP | 8.8 min | 8.8 min | %0 | %0 |

"Kalıcı yakınsama", hataların oturumun sonuna kadar yatayda 5 cm'nin, yükseklikte 10 cm'nin altında kalması demektir. Medyanlar iki farklı dünyayı gizliyor. Akşam ve gece ile sabah saatlerinin çoğunda düzlemle yapılan ağ çözümü bir ila beş dakika sonra, yani ötekilerin hepsinden daha çabuk hazırdı. İyonosferin etkin olduğu,
UTC ile saat 10 ile 16 arasında ise düzeltmeler 5 ila 10 cm yanlıştı ve aynı çözüm bir buçuk saatten uzun süre (medyan) istedi. İyonosferi *kestiren* tek baz, günün her saatinde 9 ila 15 dakikada hazır oldu. Tam sayılar bir kez doğru bulununca bütün yöntemlerin doğruluğu aynıydı: yatayda
yaklaşık 1 cm, yükseklikte 2 cm.

Buradan çıkan ders: ağ RTK'sı güven karşılığında zaman kazandırır. Ağa inandığı için hızlıdır, ağ yanılınca o da yanılır.

## 21.10 Kalite göstergeleri

Rover, güvenip güvenemeyeceğini nereden bilebilir? Bunu ona ağın kendisi söyleyebilir; yeter ki enterpolasyonun gerektirdiğinden daha çok istasyonu olsun.

**Düzlemin residual'ları.** Master'dan geçen düzlemin iki bilinmeyeni vardır. $n>2$ yardımcı istasyon varsa $\hat{\mathbf v}=\mathbf r-\mathbf X\hat{\mathbf g}$ residual'ları, hataların bir düzlemden ne kadar saptığını gösterir:

```math
\hat\sigma_e=\sqrt{\frac{\hat{\mathbf v}^\top\hat{\mathbf v}}{n-2}} \tag{21.25}
```

**Birini dışarıda bırakma.** $a$ istasyonunun değerini bütün ötekilerden enterpole edin ve kendi ölçülen değeriyle karşılaştırın. Bu, oradaki bir rover'ın durumunun tıpatıp aynısıdır; tek fark uzaklıkların daha büyük olmasıdır, bu yüzden sonuç kötümser bir tahmindir. (21.18)'e göre bu sonuç uzaklıkların
karesiyle ölçeklenebilir bile.

Böyle sayılar dispersif ve dispersif olmayan parça için ayrı ayrı hesaplanıp rover'a gönderilirse 21.7 kısmındaki sabit belirsizliğin yerini alabilir. Kendisine "iyonosfer 8 cm belirsiz" denen bir rover bekler, onu kestirir ve yanlış tam sayılara sabitlenmez. Üçgen yönteminde redundancy yoktur; yalnızca üç
istasyondan hiçbir gösterge hesaplanamaz.

İyonosfer etkinse dört şey yardım eder: daha sık bir ağ; iyonosfer için düzlemden daha iyi bir model; geriye kalan iyonosferi rover'da gerçekçi bir belirsizlikle kestirmek; daha çok uydu ve frekans.

## 21.11 Ağ RTK'sından PPP'ye

Ağ RTK'sı ile PPP birbirinin karşıtı gibi görünür: biri yakındaki istasyonlara göre farkları, öteki küresel bir ağın ürünlerini kullanır. Gerçekte aralarında kesintisiz bir yol vardır.

(21.4) denklemini fark almadan düşünelim. $m$ istasyonu konumunu bilir. Ölçü eksi hesaplanan uzaklık şudur:

```math
L^s_{m,j}-\rho^s_m=c\,dt_m-c\,dt^s+T^s_m-\mu_jI^s_m+\lambda_jN^s_{m,j}+\beta_{m,j}+\beta^s_j+o^s_m \tag{21.26}
```

Bu tek sayı, $s$ uydusunun istasyonun yakınında görülen *bütün* hatalarını içerir: saat, yörünge, atmosfer, bias'lar. Rover bunu kendi ölçüsünden çıkarırsa tekli farkı oluşturmuş olur. Başka bir deyişle, bir base istasyonuna göre fark, tek bir istasyondan gelen düzeltmeyi almış farksız bir ölçüyle aynı şeydir.
[Zou vd. (2013)][zou-2013] böyle farksız düzeltmelerle bir ağ RTK'sı kurdu. Rover o zaman PPP'deki gibi çalışır; ambiguity'leri, ağınkilere göre tam sayıdır.

Bir sonraki adım (21.26) toplamını parçalarına ayırmaktır: uydu saatleri ve bias'ları, yörüngeler, bir iyonosfer haritası, bir troposfer haritası. Buna *durum uzayı gösterimi* (state-space representation) denir ([Wübbena vd., 2005][wubbena-2005]); bunun karşıtı, toplamı ileten *gözlem uzayı gösterimidir*
(observation-space representation). Üstünlükleri şunlardır: her parça kendi hızında gönderilebilir, parçalar geniş alanlarda geçerlidir ve tek bir veri akışı istenen sayıda kullanıcıya yeter. Bölgesel bir ağın iyonosferini ve troposferini de alan tam sayılı PPP'ye **PPP-RTK** denir. PPP-RTK, ağ RTK'sının kısa bekleme süresini
PPP'nin geniş geçerliliğiyle birleştirir. (21.26)'daki parçalardan hangilerinin gerçekten ayrılabildiği, hangilerinin yalnızca birlikte belirlenebildiği, [16.](16-uncombined-ppp.md) ve [19.](19-ppp-ar.md) bölümlerde karşılaştığımız kestirilebilirlik (estimability) kuramının sorusudur ([Odijk vd., 2016][odijk-2016]).

| | gerekenler | ilk fix | sınırlayan |
|---|---|---|---|
| RTK | 10 ila 20 km içinde bir istasyon | saniyeler | uzaklık |
| ağ RTK'sı | kullanıcının çevresinde 50 ila 70 km'de bir istasyon | saniyeler ile dakikalar arası | istasyonlar arasındaki iyonosfer |
| tam sayılı PPP | küresel ürünler | 10 dakika kadar | iyonosferi ayırmak için gereken süre |
| PPP-RTK | küresel ürünler ve bölgesel bir ağ | saniyeler ile dakikalar arası | bölgesel iyonosferin kalitesi |

(Büyüklük mertebeleri.)

## 21.12 Sık yapılan hatalar

* Rover kısa bir baz görüyor diye **en yakın istasyonun yettiğini sanmak.** Sanal istasyon, o yerdeki gerçek bir istasyonun değil, ağın hatalarını taşır.
* **Tam sayı düzeyleri ya da pivot uyduları farklı değerleri enterpole etmek.** Sonuç, dalga boyunun kesirleri ya da metreler kadar yanlış olur.
* **Ekstrapolasyon yapmak.** Formüller itiraz etmez.
* Sanal istasyona olan baz yalnızca birkaç metre diye **rover'da iyonosferi sıfır almak.**
* **Yüksekliği unutmak.** Yatay enterpolasyon, rover'ın master'dan 800 m yukarıda olduğunu bilmez. Bununla troposfer modeli ilgilenmelidir.
* **Hareketli bir rover'ı ilk sanal istasyonunda bırakmak.** Düzeltmeler, hesaplandıkları konum için geçerlidir. Birkaç kilometre sonra yeniden hesaplanmaları gerekir.
* **Bir ağı gece saatlerine bakarak değerlendirmek.**

## Özet

* Bir bazın hataları uzunluğuyla büyür. Baskın olan iyonosferdir (dispersif); troposfer ve yörünge (dispersif olmayan) daha küçüktür.
* Koordinatları bilinen ve tam sayıları çözülmüş bir ağ, master'dan yardımcı istasyonlara giden bazların hatalarını ölçer: $r^s_a=e^s_a-e^p_a$. Pivot uydu, bir istasyonda ortak olan her şeyi giderir.
* Bütün istasyonlar master'ın ambiguity düzeyinde olmalıdır; yoksa kesirli ağırlıklar rover'ın tam sayılarını bozar.
* Enterpolasyon: en küçük normlu ağırlıklar $\boldsymbol\alpha=\mathbf B^\top(\mathbf B\mathbf B^\top)^{-1}\mathbf b$ (serbest düzlem), master'dan geçen düzlem $\hat{\mathbf g}=(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf r$ ya da bir üçgen. Üç istasyonda bunlar özdeştir.
* Enterpolasyon hatası istasyon aralığının karesiyle büyür, $\frac18qD^2$. Ağın dışında gürültü de hata da sınırsız büyür.
* İki frekansla hatalar $I=(r_1-r_2)/(\mu_2-1)$ ve $n=r_1+I$ olarak ayrılır.
* VRS, FKP ve MAC, kimin enterpole ettiği ve neyin iletildiği bakımından ayrılır. Sanal istasyon master'ın saatini, bias'larını ve tam sayılarını, kendi yerinin ise geometrisini taşır.
* Rover'da kalan hata, master'a olan uzaklığa bağlı değildir. İyonosfere sabit bir belirsizlik verin.
* Ölçülen: ilk fix 12.8 dakika yerine 2.5 dakikada; ama master'dan 23 ila 136 km uzaktaki yardımcı istasyonlarla öğle saatlerinde güvenilmez.

## Alıştırmalar

**21.1** Bir uydunun yayın yörüngesi 2 m yanlıştır. 10, 100 ve 1000 km'lik bazlarda bir ikili farkın hatası ne kadar büyüyebilir? Hangi uzunluktan sonra 5 mm'yi aşar?

**21.2** İki referans istasyonu, master ile A, birbirinden 80 km uzaktadır. Bir uydunun master'a göre hatası A'da $+48$ mm'dir. Rover ikisi arasındaki çizgi üzerinde, master'dan 30 km uzaktadır. Düzeltmeyi hesaplayın. Ağ, bu uydunun A'daki ambiguity'sini L1'in bir çevrimi kadar yanlış çözmüş olsun.
Rover o zaman ne alır ve ikili farkı ne kadar yanlış olur?

**21.3** Bir uydunun L1 ve L2'deki düzeltmeleri $r_1=-62$ mm ve $r_2=-108$ mm'dir. İyonosfer parçasını, dispersif olmayan parçayı ve iki kodun düzeltmelerini hesaplayın.

**21.4** (Kanıt) Üçten çok istasyonu olan bir ağda, tam olarak bir $a$ yardımcı istasyonunda bulunan rover için üçgen yönteminin $r_a$ değerini geri verdiğini, düzlemin ve doğrusal kombinasyonun ise genel olarak vermediğini gösterin. Bu, son iki yöntem hakkında ne söyler?

**21.5** (Kanıt) Rover bütün istasyonların ağırlık merkezindeyse doğrusal kombinasyonun (21.13) ağırlıklarının hepsinin $1/(n+1)$ olduğunu gösterin. Ağırlık merkezi master'ın kendisi olan bir ağda, master'dan geçen düzlemin ağırlıkları bu durumda ne olur?

**21.6** (21.18) ile, enterpolasyon hatasını 2 cm'nin altında tutan en büyük istasyon aralığını bulun: (a) genliği 5 cm, boyu 200 km olan, (b) genliği 3 cm, boyu 100 km olan bir iyonosfer dalgası için.

**21.7** (Bilgisayar) 21.8 kısmındaki simülasyonu 100 mm'lik bir dalgayla yineleyin. Ağın tam sayıları neden artık her zaman doğru değil? Sonra yalnızca doğru oldukları epokları kullanın ve sonuçları karşılaştırın.

**21.8** (Bilgisayar) Örnekteki ağ için doğrusal kombinasyonun gürültü çarpanı $\sqrt{\sum\alpha_i^2}$'yi $-150$ ile $150$ km arasındaki bir grid üzerinde hesaplayın. Nerede en küçüktür? Nerede 1'i aşar, yani nerede bir düzeltme tek bir istasyonun ölçüsünden daha gürültülüdür?

## Nerede kullanılıyor

* `positioning.network.network_corrections`, master ile yardımcı istasyonlar arasındaki bazları bilinen koordinatlarla çözer, tam sayıları birbiriyle tutarlı on epoktan sonra tutar (`_hold_integers`) ve değerleri bir pivot uyduya göre yazar (`_to_pivot`).
* `NetworkCorrections.at(position, method)` enterpolasyonu yapar: `"vrs"` (21.13), `"fkp"` (21.16), `"mac"` (21.17); `gradients` (21.15)'i verir, `split` (21.21)'dir, `code_corrections` 21.6 kısmındaki kod düzeltmeleridir.
* `virtual_station`, (21.22)'yi tam uzaklıklar, gönderilme anları, troposfer modeli ve gelgitlerle hesaplar; `corrected_master` düzeltmeleri master'ın ölçülerine uygular.
* `rover_config` iyonosferin sabit belirsizliğini (2 cm) ayarlar ve troposfer bilinmeyenini kapatır.
* `pipeline.network_rtk_auto` ve `pygnsslab nrtk` komutu bütün zinciri çalıştırır.

Yazılımdaki basitleştirmeler: gerçek zamanlı değil, dosyalarla çalışır; düzeltmeler her çalıştırmada rover'ın tek bir konumu için hesaplanır; kalite göstergesi ve ekstrapolasyon yoktur; iki frekans kullanılır, GLONASS yoktur. Dispersif ve dispersif olmayan parça aynı ağırlıklarla enterpole edilir.

## Okuma önerileri

* [Han ve Rizos (1996)][han-rizos-1996]: referans istasyonlarının doğrusal kombinasyonu.
* [Wübbena vd. (2001)][wubbena-2001]: ağ teknikleri ve alan düzeltme parametreleri.
* [Euler vd. (2001)][euler-2001]: master-auxiliary concept ve ortak ambiguity düzeyi.
* [Landau vd. (2002)][landau-2002]: sanal referans istasyonları.
* [Zou vd. (2013)][zou-2013]: farksız ağ RTK'sı.
* [Odijk vd. (2016)][odijk-2016]: bir ağın ve onun PPP-RTK kullanıcılarının hangi parametreleri kestirebildiği.

[euler-2001]: appendix-e-bibliography.md#euler-2001
[han-rizos-1996]: appendix-e-bibliography.md#han-rizos-1996
[landau-2002]: appendix-e-bibliography.md#landau-2002
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wubbena-2001]: appendix-e-bibliography.md#wubbena-2001
[wubbena-2005]: appendix-e-bibliography.md#wubbena-2005
[zou-2013]: appendix-e-bibliography.md#zou-2013
