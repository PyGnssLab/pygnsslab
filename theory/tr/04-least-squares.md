# 4. En küçük kareler

Gereğinden çok ölçü yaparız ve bu ölçüler birbiriyle küçük miktarlarda çelişir. Sonuç olarak hangi konumu vermeliyiz, bu konumun doğruluğu nedir ve ölçülerden birinin
hatalı olduğunu nasıl fark ederiz? Bu bölüm bu üç soruyu yanıtlıyor. Gereken ön bilgi, [1. bölümdeki](01-the-idea.md) konum belirleme fikri ile [ek A'daki](appendix-a-mathematics.md)
matris kuralları ve biraz istatistiktir. Kitapta bundan sonra hesaplanan her şey bu bölüme dayanır: [5. bölümün](05-kalman-filter.md) filtresi de en küçük karelerin başka
bir biçimidir.

## 4.1 Neden gerekenden çok ölçü yaparız?

Bir alıcının dört bilinmeyeni vardır: üç koordinat ve kendi saat hatası. Dört uydu dört denklem verir, dört denklem de dört bilinmeyeni belirler. Bugün bir alıcı aynı anda
10 ile 40 arasında uydu görüyor. Neden hepsini kullanalım?

* **Doğruluk.** Her ölçünün rastgele bir hatası vardır. Çok sayıda ölçünün hataları birbirini kısmen götürür.
* **Kontrol.** Dört ölçüyle çözüm, ölçüler ne olursa olsun kusursuz uyar. İçlerinden biri 100 m hatalıysa konum yanlış çıkar ve bunu bize hiçbir şey haber vermez. Ötekilerle
  çelişebilen ilk ölçü beşincisidir.
* **Belirsizlik.** Çelişkilerin büyüklüğü, ölçülerin ne kadar iyi olduğunu gösterir.

Ölçü sayısı ile bilinmeyen sayısı arasındaki farka **redundancy** (fazla ölçü sayısı) ya da *serbestlik derecesi* denir. Bir dengelemenin (adjustment) en yararlı sayısı budur,
çünkü kalite hakkında öğrendiğimiz her şey ondan gelir.

Hatalar genellikle üçe ayrılır. *Rastgele hatalar* (gürültü) bir ölçüden ötekine kuralsız değişir. *Sistematik hatalar* birçok ölçüde aynıdır; yanlış yazılmış bir
anten yüksekliği ya da modellemediğimiz bir atmosfer gecikmesi buna örnektir. *Kaba hatalar* ya da *outlier'lar* (kaba hatalı ölçüler) tek tek ölçülerde görülen büyük
hatalardır. En küçük kareler birinci tür için yapılmıştır. İkinci türün modellenmesi, yani bir formülle ya da ek bir bilinmeyenle anlatılması gerekir. Üçüncü türün ise
bulunup çıkarılması gerekir (4.14 kısmı).

## 4.2 En basit durum: ortalama

Bir $x$ uzunluğunu beş kez ölçüyor ve metre biriminde şunları buluyoruz:

```math
y_1=100.012,\quad y_2=100.018,\quad y_3=100.009,\quad y_4=100.015,\quad y_5=100.016 .
```

Hiçbir $x$ değeri beşiyle birden uyuşmaz. Aday bir $x$ için uyumsuzluklar $v_i=y_i-x$ değerleridir; bunlara **residual** denir. **En küçük kareler ilkesi** şunu söyler:
residual'ların kareleri toplamını en küçük yapan $x$ değerini seçin ([Ghilani, 2017][ghilani-2017], 11. bölüm):

```math
\Omega(x)=\sum_{i=1}^{m}(y_i-x)^2\ \rightarrow\ \min . \tag{4.1}
```

Minimumda türev sıfırdır:

```math
\frac{d\Omega}{dx}=-2\sum_i (y_i-x)=0\quad\Rightarrow\quad \hat x=\frac1m\sum_i y_i . \tag{4.2}
```

Şapka işareti, kestirilmiş bir büyüklüğü gösterir. En küçük kareler çözümü bildiğimiz ortalamadır, burada $\hat x=100.014$ m. Demek ki en küçük kareleri ömrümüz boyunca
kullanmışız. (4.2) eşitliğinin residual'lar için söylediğine de dikkat edin: toplamları sıfırdır.

Ortalamanın doğruluğu nedir? Her ölçünün standart sapması $\sigma$ olsun ve hatalar birbirinden bağımsız olsun. Bağımsız büyüklüklerin toplamının varyansı, varyansların
toplamıdır (ek A); bir çarpan da hesaba karesiyle girer:

```math
\sigma_{\hat x}^2=\frac{1}{m^2}\,(\sigma^2+\dots+\sigma^2)=\frac{\sigma^2}{m},\qquad \sigma_{\hat x}=\frac{\sigma}{\sqrt m}. \tag{4.3}
```

Dört katı kadar ölçü, hatayı yarıya indirir. Buradaki *bağımsız* sözcüğü çok önemlidir; bağımsızlık olmayınca ne olduğunu 4.8 kısmı gösterir.

**Kalitesi farklı ölçüler.** Şimdi birinci ölçünün standart sapması $\sigma_1$, ikincininki $\sigma_2$ olsun. En iyi birleşimi $\hat x=a y_1+(1-a) y_2$ biçiminde arıyoruz. İki çarpanın
toplamı 1 olmalıdır, yoksa sonuç hatasız ölçülerle bile yanlış çıkardı. Bu birleşimin varyansı $a^2\sigma_1^2+(1-a)^2\sigma_2^2$ olur. $a$ değişkenine göre türevi sıfıra eşitlersek
$2a\sigma_1^2-2(1-a)\sigma_2^2=0$ elde ederiz. Buradan şu sonuç çıkar:

```math
a=\frac{\sigma_2^2}{\sigma_1^2+\sigma_2^2}=\frac{1/\sigma_1^2}{1/\sigma_1^2+1/\sigma_2^2},\qquad
\sigma_{\hat x}^2=\frac{1}{1/\sigma_1^2+1/\sigma_2^2}. \tag{4.4}
```

En iyi çarpanlar $w_i=1/\sigma_i^2$ ile orantılıdır. Bu sayılara **ağırlık** denir. Doğruluğu üç kat düşük olan bir ölçü dokuzda bir ağırlık alır. İkinci formül şunu söyler: ağırlıklar
toplanır ve sonucun varyansı toplam ağırlığın tersidir. Kötü bir ölçü, ağırlığı doğru olduğu sürece sonucu asla kötüleştirmez. Bu formülü aklınızda tutun: sayıların yerine
matris koyarsanız 5. bölümün tamamı bundan ibarettir.

## 4.3 Doğrusal model

Tek bilinmeyenli problem azdır. Bütün ölçüleri $m$ elemanlı bir $\mathbf y$ sütun vektöründe, bütün bilinmeyenleri de $n$ elemanlı $\mathbf x$ vektöründe toplarız. Her
ölçü bilinmeyenlerin doğrusal bir fonksiyonuysa şunu yazabiliriz:

```math
\mathbf y=\mathbf A\mathbf x+\mathbf e,\qquad E(\mathbf e)=\mathbf 0,\qquad \mathrm{Cov}(\mathbf e)=\mathbf R . \tag{4.5}
```

**Tasarım matrisi** $\mathbf A$ içinde $i$ numaralı satır $i$ numaralı ölçüye, $j$ numaralı sütun $j$ numaralı bilinmeyene aittir. $A_{ij}$ elemanı, $j$ numaralı bilinmeyen bir birim
büyüyünce $i$ numaralı ölçünün ne kadar değiştiğini söyler: $A_{ij}=\partial y_i/\partial x_j$. $\mathbf e$ vektörü gerçek hataları tutar; bunları hiçbir zaman öğrenemeyiz. $E$ beklenen
değerdir, yani ölçünün tekrarlandığını hayal ettiğimizde alınacak ortalamadır: hatalar ortalamada sıfırdır. $\mathbf R$ hataların kovaryans matrisidir: köşegeninde $\sigma_i^2$ varyansları, köşegen
dışında kovaryanslar bulunur. Bağımsız ölçüler için $\mathbf R$ köşegendir. Birinci denkleme *fonksiyonel model*, $\mathbf R$ hakkındaki ifadeye *stokastik model* denir
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm). İyi bir sonuç için ikisinin de doğru olması gerekir.

**Bütün bölüm boyunca kullanacağımız bir örnek.** Bir alıcının saati, dakikada bir GPS zamanıyla karşılaştırılıyor. Işık hızıyla çarpılmış saat hatası metre biriminde şöyledir:

| $t$ [min] | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| $y$ [m] | 3 | 5 | 6 | 10 |

Saat hatasının doğrusal büyüdüğünü varsayıyoruz: $y=x_1+x_2t$. Bilinmeyenler $x_1$ [m] ile $x_2$ [m/min] olur; ilki başlangıçtaki fark (offset), ikincisi sürüklenme hızıdır (drift).
$x_1$ bilinmeyenine göre türev 1, $x_2$ bilinmeyenine göre türev $t$ olur:

```math
\mathbf y=\begin{pmatrix}3\\5\\6\\10\end{pmatrix},\qquad
\mathbf A=\begin{pmatrix}1&0\\1&1\\1&2\\1&3\end{pmatrix},\qquad
\mathbf x=\begin{pmatrix}x_1\\x_2\end{pmatrix}.
```

Dört ölçü ve iki bilinmeyen var, redundancy ikidir.

## 4.4 Normal denklemler

Farklı ağırlıklara baştan izin veriyoruz. $\mathbf W$ simetrik bir ağırlık matrisidir; bağımsız ölçülerde köşegendir ve elemanları $w_i$ ağırlıklarıdır. Karelerin ağırlıklı
toplamını en küçük yapıyoruz:

```math
\Omega(\mathbf x)=(\mathbf y-\mathbf A\mathbf x)^\top\mathbf W(\mathbf y-\mathbf A\mathbf x). \tag{4.6}
```

**Türevle çıkarım.** Çarpımı açıyoruz. İki çapraz terim birer sayıdır. Bir sayı kendi transpozuna eşit olduğundan bu iki terim birbirine eşittir:

```math
\Omega=\mathbf y^\top\mathbf W\mathbf y-2\,\mathbf x^\top\mathbf A^\top\mathbf W\mathbf y+\mathbf x^\top\mathbf A^\top\mathbf W\mathbf A\,\mathbf x .
```

$\mathbf x^\top\mathbf b$ ifadesinin $\mathbf x$ vektörünün bütün elemanlarına göre türevi $\mathbf b$, simetrik bir $\mathbf N$ ile kurulan $\mathbf x^\top\mathbf N\mathbf x$ ifadesinin türevi de
$2\mathbf N\mathbf x$ olur (ek A). Minimumda şu eşitlik sağlanır:

```math
-2\,\mathbf A^\top\mathbf W\mathbf y+2\,\mathbf A^\top\mathbf W\mathbf A\,\hat{\mathbf x}=\mathbf 0 ,
```

Buradan **normal denklemler** çıkar:

```math
\mathbf N\hat{\mathbf x}=\mathbf b,\qquad \mathbf N=\mathbf A^\top\mathbf W\mathbf A,\quad \mathbf b=\mathbf A^\top\mathbf W\mathbf y,\qquad
\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\mathbf y . \tag{4.7}
```

Ne kadar çok ölçü olursa olsun geriye yalnız $n$ denklem kalır. Kalın yazılan $\mathbf N$ matrisinin, sonraki bölümlerdeki tam sayı ambiguity'ler $N_j$ ile hiçbir ilgisi yoktur; iki ad da
alışılmış adlardır.

**Bu gerçekten bir minimumdur.** (4.6) içine $\mathbf x=\hat{\mathbf x}+\mathbf d$ koyalım. (4.7) kullanılınca $\mathbf d$ vektörüne doğrusal bağlı terimler yok olur ve geriye şu kalır:

```math
\Omega(\hat{\mathbf x}+\mathbf d)=\Omega(\hat{\mathbf x})+\mathbf d^\top\mathbf N\,\mathbf d . \tag{4.8}
```

Son terim ağırlıklı karelerin toplamıdır: $(\mathbf A\mathbf d)^\top\mathbf W(\mathbf A\mathbf d)\ge0$. $\hat{\mathbf x}$ çözümünden uzaklaşan her adım toplamı büyütür; bunun tek istisnası, bir
$\mathbf d\neq\mathbf 0$ için $\mathbf A\mathbf d=\mathbf 0$ olmasıdır. *Rank eksikliği* denen bu istisna 4.10 kısmının konusudur.

**Geometriyle çıkarım.** $\mathbf A$ matrisinin sütunları $m$ boyutlu bir uzayda vektörlerdir. Kendi içinde çelişkisiz olan bütün ölçüler $\mathbf A\mathbf x$ biçimindedir; yani bu sütunların gerdiği
düzlemde (genel olarak alt uzayda) bulunurlar. Gerçek $\mathbf y$ ise hataları yüzünden bu düzlemin dışındadır. Düzlemin hangi noktası $\mathbf y$ vektörüne en yakındır? Dikmenin ayağı. O hâlde residual
vektörü $\hat{\mathbf v}=\mathbf y-\mathbf A\hat{\mathbf x}$, $\mathbf A$ matrisinin her sütununa dik olmalıdır:

```math
\mathbf A^\top\mathbf W\hat{\mathbf v}=\mathbf 0 . \tag{4.9}
```

![Modelin verebileceği değerlerin düzlemi dışında bir vektör olarak ölçüler ve dikmenin ayağı olarak dengelenmiş ölçüler](figures/ch04-projection.svg)

*Şekil 4.1. İzdüşüm olarak en küçük kareler. Düzlem, modelin üretebileceği bütün değerleri içerir. Dengelenmiş ölçüler, düzlemin ölçülere en yakın noktasıdır; residual'lar da
düzleme diktir.*

$\hat{\mathbf v}$ açık yazılırsa bu yine (4.7) eşitliğidir. Bu uzayda uzunlukların ve açıların nasıl ölçüleceğini $\mathbf W$ matrisi belirler. Bütün ağırlıklar eşitse bildiğimiz geometri
geçerlidir. *Normal denklemler* adı buradan gelir: normal, dik demektir.

**Örneğin elle çözümü.** Eşit ağırlıklarla, yani $\mathbf W=\mathbf I$ ile:

```math
\mathbf N=\begin{pmatrix}4&6\\6&14\end{pmatrix},\qquad \mathbf b=\begin{pmatrix}3+5+6+10\\0\cdot3+1\cdot5+2\cdot6+3\cdot10\end{pmatrix}=\begin{pmatrix}24\\47\end{pmatrix}.
```

Determinant $4\cdot14-6\cdot6=20$ olduğundan:

```math
\mathbf N^{-1}=\frac1{20}\begin{pmatrix}14&-6\\-6&4\end{pmatrix},\qquad
\hat{\mathbf x}=\frac1{20}\begin{pmatrix}14\cdot24-6\cdot47\\-6\cdot24+4\cdot47\end{pmatrix}=\begin{pmatrix}2.7\\2.2\end{pmatrix}.
```

Saat başlangıçta 2.7 m ilerideymiş ve dakikada 2.2 m daha ileri gidiyor. Residual'lar $0.3,\ 0.1,\ -1.1,\ 0.7$ m olur. Toplamları sıfırdır; (4.9) eşitliğinin istediği gibi
$0\cdot0.3+1\cdot0.1-2\cdot1.1+3\cdot0.7$ da sıfırdır. Elle yapılan her dengeleme için bu yararlı bir kontroldür.

## 4.5 Hangi ağırlıklar doğrudur?

Şimdiye kadar $\mathbf W$ serbestti. Şimdi bir seçimin bütün ötekilerden iyi olduğunu gösteriyoruz:

```math
\mathbf W=\mathbf R^{-1}, \tag{4.10}
```

Yani ağırlık matrisi, ölçülerin kovaryans matrisinin tersi olmalıdır. Bağımsız ölçüler için bu, (4.4) eşitliğindeki gibi $w_i=1/\sigma_i^2$ demektir. Bunun birbirine bağlı olmayan iki
gerekçesi vardır.

**En iyi doğrusal yansız kestirim.** Herhangi bir $\mathbf L$ matrisiyle yazılan $\mathbf x'=\mathbf L\mathbf y$ biçimindeki bütün kestirimleri düşünün. Kestirimin ortalamada doğru, yani *yansız* (unbiased)
olmasını istiyoruz: her $\mathbf x$ için $E(\mathbf x')=\mathbf L\mathbf A\mathbf x=\mathbf x$. Bunun için $\mathbf L\mathbf A=\mathbf I$ olmalıdır. (4.10) ağırlıklarıyla en küçük kareler bu kestirimlerden biridir:
$\mathbf L_0=\mathbf N^{-1}\mathbf A^\top\mathbf R^{-1}$. Ötekilerin her biri, $\mathbf D\mathbf A=\mathbf 0$ olmak üzere $\mathbf L=\mathbf L_0+\mathbf D$ diye yazılabilir. Kovaryans yayılma yasasına (ek A) göre
$\mathbf L\mathbf y$ vektörünün kovaryansı $\mathbf L\mathbf R\mathbf L^\top$ olur:

```math
\mathbf L\mathbf R\mathbf L^\top=\mathbf L_0\mathbf R\mathbf L_0^\top+\mathbf D\mathbf R\mathbf D^\top
+\mathbf L_0\mathbf R\mathbf D^\top+(\mathbf L_0\mathbf R\mathbf D^\top)^\top .
```

Çapraz terim yok olur: $\mathbf L_0\mathbf R\mathbf D^\top=\mathbf N^{-1}\mathbf A^\top\mathbf R^{-1}\mathbf R\mathbf D^\top=\mathbf N^{-1}(\mathbf D\mathbf A)^\top=\mathbf 0$. Geriye şu kalır:

```math
\mathrm{Cov}(\mathbf x')=\mathrm{Cov}(\hat{\mathbf x})+\mathbf D\mathbf R\mathbf D^\top . \tag{4.11}
```

Eklenen matris hiçbir varyansı küçültemez, çünkü $\mathbf a^\top\mathbf D\mathbf R\mathbf D^\top\mathbf a$ her $\mathbf a$ vektörü için kendisi de bir varyanstır. Demek ki hiçbir bilinmeyen ve bilinmeyenlerin hiçbir
birleşimi için, varyansı daha küçük bir doğrusal yansız kestirim yoktur. Bu, Gauss-Markov teoremidir ([Koch, 1999][koch-1999], 3. bölüm). Teorem hataların dağılımının biçimi hakkında hiçbir varsayım yapmaz,
yalnız $\mathbf R$ matrisinin bilindiğini varsayar.

**En olası değer.** Hatalar normal dağılımlıysa, verilen bir $\mathbf x$ için ölçülerin olasılık yoğunluğu şöyledir:

```math
p(\mathbf y\mid\mathbf x)=\frac{1}{\sqrt{(2\pi)^m\det\mathbf R}}\ \exp\!\Bigl(-\tfrac12(\mathbf y-\mathbf A\mathbf x)^\top\mathbf R^{-1}(\mathbf y-\mathbf A\mathbf x)\Bigr). \tag{4.12}
```

*En büyük olabilirlik* (maximum likelihood) kestirimi, elde edilen $\mathbf y$ ölçülerini en olası kılan $\mathbf x$ vektörüdür. Üstel fonksiyon, üssündeki karesel biçimin en küçük olduğu yerde en
büyüktür; bu karesel biçim de $\mathbf W=\mathbf R^{-1}$ ile (4.6) ifadesidir. Normal dağılımlı hatalarda en küçük kareler ile en büyük olabilirlik aynı şeydir. Bu, en küçük karelerin zayıf olduğu yeri de
gösterir: gerçekte outlier'lar (4.12) eşitliğinin izin verdiğinden çok daha sıktır ve residual'ların karesi alındığı için tek bir outlier bile çözümü güçlü biçimde kendine çeker.

**Ağırlıklar yanlışsa ne olur?** $\mathbf L\mathbf A=\mathbf I$ her $\mathbf W$ için geçerli olduğundan kestirim yansız kalır. Yalnız artık en iyisi değildir. Bu yüzden sonuç, ağırlıklardaki orta büyüklükteki hatalardan az etkilenir. Hesapladığımız *kovaryans* ise doğrudan yanlış olur. Genel olarak, ağırlıklar $\mathbf W$ ve gerçek kovaryans $\mathbf R$ ise şu geçerlidir:

```math
\mathrm{Cov}(\hat{\mathbf x})=\mathbf N^{-1}\mathbf A^\top\mathbf W\,\mathbf R\,\mathbf W\mathbf A\mathbf N^{-1},\qquad \mathbf N=\mathbf A^\top\mathbf W\mathbf A . \tag{4.13}
```

## 4.6 Sonuçların doğruluğu nedir?

**Bilinmeyenler.** $\mathbf W=\mathbf R^{-1}$ alınırsa (4.13) eşitliği $\mathbf N^{-1}\mathbf N\mathbf N^{-1}$ olur. Buradan şu çıkar:

```math
\mathbf Q_{\hat x}=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}=\mathbf N^{-1}. \tag{4.14}
```

Zaten hesaplamak zorunda olduğumuz normal denklem matrisinin tersi, sonucun kovaryans matrisidir. Ölçülerin kendisi bu matriste görünmez. Bir ölçmenin doğruluğunu, daha ölçme yapılmadan, yalnız
$\mathbf A$ geometrisinden ve varsayılan $\mathbf R$ doğruluğundan hesaplayabiliriz. [13. bölümdeki](13-single-point-positioning.md) *dilution of precision* bundan başka bir şey değildir.

Örneğimizde her karşılaştırma için $\sigma=1$ m olsun. O zaman $\mathbf Q_{\hat x}=\mathbf N^{-1}$ matrisinin elemanları $14/20$, $4/20$ ve $-6/20$ olur. Offset'in standart sapması
$\sqrt{0.7}=0.84$ m, drift'inki $\sqrt{0.2}=0.45$ m/min bulunur. Kovaryans negatiftir, $-0.3$: offset fazla büyük kestirilmişse drift büyük olasılıkla fazla küçüktür.

**Bilinmeyenlerin fonksiyonları.** $t=5$ için öngörü $\hat x_1+5\hat x_2=13.7$ m olur. $\mathbf f=(1,\ 5)^\top$ ile bunun varyansı
$\mathbf f^\top\mathbf Q_{\hat x}\mathbf f=0.7+2\cdot5\cdot(-0.3)+25\cdot0.2=2.7$, standart sapması 1.6 m çıkar. Kovaryansı hesaba katmasaydık $\sqrt{5.7}=2.4$ m bulurduk. Kovaryanslar ayrıntı değildir.

**Residual'lar.** Dengelenmiş ölçüler $\hat{\mathbf y}=\mathbf A\hat{\mathbf x}=\mathbf H\mathbf y$ olur; buradaki matris şudur:

```math
\mathbf H=\mathbf A\mathbf N^{-1}\mathbf A^\top\mathbf W . \tag{4.15}
```

Bu matris, şekil 4.1'deki izdüşümü yapar. İki kez izdüşüm almak hiçbir şeyi değiştirmez: $\mathbf H\mathbf H=\mathbf A\mathbf N^{-1}(\mathbf A^\top\mathbf W\mathbf A)\mathbf N^{-1}\mathbf A^\top\mathbf W=\mathbf H$. Residual'lar
$\hat{\mathbf v}=(\mathbf I-\mathbf H)\mathbf y$ olur; $(\mathbf I-\mathbf H)\mathbf A=\mathbf 0$ olduğundan yalnız hataların fonksiyonudurlar: $\hat{\mathbf v}=(\mathbf I-\mathbf H)\mathbf e$. Kovaryansları şöyledir:

```math
\mathbf Q_{\hat v}=(\mathbf I-\mathbf H)\mathbf R(\mathbf I-\mathbf H)^\top=\mathbf R-\mathbf A\mathbf Q_{\hat x}\mathbf A^\top . \tag{4.16}
```

Son adımı görmek için $\mathbf H\mathbf R=\mathbf A\mathbf Q_{\hat x}\mathbf A^\top$ yazın (bu matris simetriktir) ve $\mathbf H\mathbf H=\mathbf H$ özelliğini kullanın. Residual'lar ortalamada hatalardan *küçüktür*: ölçünün
varyansından dengelenmiş ölçünün varyansı çıkarılır. Bu yüzden residual'ların saçılması ölçülerin doğruluğu değildir, konumun doğruluğu hiç değildir.

Kestirimler ile residual'lar korelasyonsuzdur (alıştırma 4.4). Bu, şekil 4.1'deki dik açının matris diliyle söylenişidir.

**Redundancy sayıları.** $\mathbf I-\mathbf H$ matrisinin köşegen elemanları şunlardır:

```math
r_i=1-H_{ii}. \tag{4.17}
```

$i$ numaralı ölçü $\nabla_i$ kadar hatalı (kaba hata için alışılmış simge budur; burada uydular arası fark anlamına gelmez), ötekiler doğruysa, bu ölçünün residual'ı $r_i\nabla_i$ kadar değişir. Demek ki
$r_i$, bir hatanın o ölçünün kendi residual'ında görünen payıdır. Bağımsız ölçülerde 0 ile 1 arasında kalır ve $\sigma_{\hat v_i}=\sqrt{r_i} \sigma_i$ olur. Bütün redundancy sayılarının toplamı redundancy'nin
kendisidir:

```math
\sum_i r_i=m-\mathrm{tr}(\mathbf H)=m-\mathrm{tr}(\mathbf N^{-1}\mathbf A^\top\mathbf W\mathbf A)=m-n , \tag{4.18}
```

Bunun nedeni, iz alınırken bir çarpımın çarpanlarının çevrimsel olarak yer değiştirebilmesidir. Örneğimizde $H_{ii}=(14-12t+4t^2)/20$, dolayısıyla $r=(0.3,\ 0.7,\ 0.7,\ 0.3)$ ve toplamı 2 olur. Birinci karşılaştırmadaki 10 m
büyüklüğünde bir hata, orada yalnız 3 m residual bırakır. Geri kalan 7 m kestirilen doğruya geçer. Aralığın uçlarındaki ölçüler ortadakilerden daha kötü kontrol edilir, çünkü onların ötesinde ölçü yoktur. Eşit
ağırlıklarla GNSS'te en alçak uydular için de aynısı geçerlidir. Alçak uydulara az etki tanıyan 4.13 kısmındaki ağırlıklarla ise durum tersine döner: o zaman görülmesi en zor hata, ağırlığı büyük olan zenite yakın
uydunun hatasıdır.

![Bir saatin dört karşılaştırmasından geçen doğru ve doğrunun ilk karşılaştırmadaki bir hataya tepkisi](figures/ch04-line.svg)

*Şekil 4.2. Saat örneği. Solda dengelenmiş doğru ve residual'lar. Sağda birinci ölçü 10 m hatalı. Doğru bu ölçünün peşinden gider ve hatanın yalnız %30'u residual olarak kalır; bu, o ölçünün redundancy
sayısıdır.*

Aynı hesap birkaç satır Python ile:

```python
import numpy as np

t = np.array([0.0, 1.0, 2.0, 3.0])
y = np.array([3.0, 5.0, 6.0, 10.0])
A = np.column_stack([np.ones(4), t])
R = np.eye(4)                               # standard deviation 1 m
W = np.linalg.inv(R)

N = A.T @ W @ A
Qx = np.linalg.inv(N)
x = Qx @ A.T @ W @ y
v = y - A @ x
H = A @ Qx @ A.T @ W
print("estimate          ", x.round(3))
print("standard deviation", np.sqrt(np.diag(Qx)).round(3))
print("residuals         ", v.round(3))
print("redundancy numbers", (1 - np.diag(H)).round(3), " sum", (4 - np.trace(H)).round(3))
```

```text
estimate           [2.7 2.2]
standard deviation [0.837 0.447]
residuals          [ 0.3  0.1 -1.1  0.7]
redundancy numbers [0.3 0.7 0.7 0.3]  sum 2.0
```

## 4.7 Varyans faktörü

Residual'lar varsaydığımız doğruluğa uyuyor mu? Karelerin ağırlıklı toplamı $\Omega=\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}$ bunu tek bir sayıyla ölçer. Hangi değeri bekleriz? Bir sayı kendi izine eşittir ve iz alınırken
matrisler çevrimsel olarak yer değiştirebilir; o hâlde $\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}=\mathrm{tr}(\mathbf W\hat{\mathbf v}\hat{\mathbf v}^\top)$. $\hat{\mathbf v}$ vektörünün ortalaması sıfır olduğundan
$\hat{\mathbf v}\hat{\mathbf v}^\top$ matrisinin beklenen değeri $\mathbf Q_{\hat v}$ kovaryansıdır. (4.16) ve (4.18) ile şunu buluruz:

```math
E(\Omega)=\mathrm{tr}(\mathbf W\mathbf Q_{\hat v})=\mathrm{tr}(\mathbf I-\mathbf H)=m-n . \tag{4.19}
```

Bu nedenle **kestirilen varyans faktörü** şöyle tanımlanır ([Koch, 1999][koch-1999], 3. bölüm):

```math
\hat\sigma_0^2=\frac{\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}}{m-n}. \tag{4.20}
```

Model doğruysa beklenen değeri 1'dir. 4.2 kısmındaki ortalama için $\mathbf W=\mathbf I$ alınırsa bu, paydasında $m-1$ bulunan bildik formül olur. Saat örneğinde $\Omega=0.09+0.01+1.21+0.49=1.8$ ve
$\hat\sigma_0^2=0.9$ olur.

**Dağılımı.** Rastlantıyla 1'den ne kadar uzaklaşabilir? Hatalar normal dağılımlı olsun. $\mathbf W^{1/2}$ matrisiyle ($\mathbf W^{1/2}\mathbf W^{1/2}=\mathbf W$ olan bir matris)
$\tilde{\mathbf v}=\mathbf W^{1/2}\hat{\mathbf v}$ ve $\tilde{\mathbf e}=\mathbf W^{1/2}\mathbf e$ vektörlerini kuruyoruz. $\tilde{\mathbf e}$ vektörünün elemanları bağımsızdır ve standart sapmaları 1'dir. Bu birimlerde
şekil 4.1 bildiğimiz geometriye uyar: $\tilde{\mathbf v}$, $\tilde{\mathbf e}$ vektörünün $n$ boyutlu bir düzleme dik olan parçasıdır. Eksenleri, ilk $n$ tanesi düzlemin içinde kalacak biçimde döndürüyoruz. Bağımsız standart normal
sayılar döndürülünce yine bağımsız standart normal sayılar çıkar. O hâlde $\tilde{\mathbf v}$ uzunluğunun karesi, geri kalan $m-n$ sayının karelerinin toplamıdır:

```math
\Omega=z_1^2+z_2^2+\dots+z_{m-n}^2\ \sim\ \chi^2_{m-n}. \tag{4.21}
```

Bu, serbestlik derecesi $m-n$ olan **ki-kare dağılımının** (chi-square) tanımıdır. Tek bir $z^2$ değerinin ortalaması 1, varyansı 2'dir; bu yüzden $\Omega$ değerinin ortalaması $m-n$, varyansı $2(m-n)$ olur. Varyans
faktörünün standart sapması şöyledir:

```math
\sigma(\hat\sigma_0^2)=\sqrt{\frac{2}{m-n}} . \tag{4.22}
```

Redundancy 2 ise bu değer 1 olur: örnekteki 0.9 hiçbir anlam taşımaz. Redundancy 200 ise 0.1 olur. Varyans faktörü ancak redundancy büyükse bir şey söyler.

**Onunla ne yapmalı?** $\hat\sigma_0^2$ değeri 1'den açıkça farklıysa üç neden olabilir: varsayılan doğruluk yanlıştır, fonksiyonel model yanlıştır (bir şey modellenmemiştir) ya da outlier'lar vardır. Yalnız doğruluğun
genel düzeyi bilinmiyorsa, yani bilinmeyen bir $\sigma_0^2$ ile $\mathrm{Cov}(\mathbf e)=\sigma_0^2\mathbf R$ ise, $\hat{\mathbf x}$ kestirimi değişmez, çünkü $\sigma_0^2$ (4.7) içinde sadeleşir. Kovaryans ise ölçeklenir:

```math
\mathrm{Cov}(\hat{\mathbf x})=\hat\sigma_0^2\,\mathbf Q_{\hat x}. \tag{4.23}
```

Redundancy iki ya da üçken bulunan bir faktörle ölçeklemek risklidir, çünkü faktörün kendisi çok belirsizdir. Temkinli bir orta yol, yalnız yukarı doğru, yani $\max(\hat\sigma_0^2,1)$ ile ölçeklemektir.

## 4.8 Korelasyonlu ölçüler

İki ölçü ortak bir hata taşıyorsa korelasyonludur. (4.10) ağırlık matrisi o zaman köşegen olmaz, ama bütün formüller geçerli kalır. Her zaman bağımsız duruma da dönülebilir: Cholesky çarpanı
$\mathbf R=\mathbf G\mathbf G^\top$ ile ($\mathbf G$ alt üçgen matristir) dönüştürülen $\mathbf G^{-1}\mathbf y=\mathbf G^{-1}\mathbf A\mathbf x+\mathbf G^{-1}\mathbf e$ ölçülerinin kovaryansı
$\mathbf G^{-1}\mathbf R\mathbf G^{-\top}=\mathbf I$ olur. Buna *beyazlatma* (whitening) denir. GNSS için üç durum önemlidir.

**Ortak hata.** Tek bir büyüklüğün $m$ ölçüsünde $\sigma$ büyüklüğünde bağımsız hatalar, ayrıca hepsinde aynı olan tek bir $\sigma_c$ hatası bulunsun. Ortalama, ortak hatanın tamamını içerir:

```math
\sigma_{\hat x}^2=\frac{\sigma^2}{m}+\sigma_c^2 . \tag{4.24}
```

Ne kadar uzun süre ölçersek ölçelim, sonuç $\sigma_c$ değerinden daha iyi olmaz.

**Farklar.** Üç uydunun $y_1,y_2,y_3$ ölçülerinden $d_1=y_1-y_2$ ve $d_2=y_1-y_3$ farklarını kuruyoruz. $\mathbf d=\mathbf D\mathbf y$ ile kovaryans, yayılma yasasından bulunur:

```math
\mathbf D=\begin{pmatrix}1&-1&0\\1&0&-1\end{pmatrix},\qquad \mathbf D\,\sigma^2\mathbf I\,\mathbf D^\top=\sigma^2\begin{pmatrix}2&1\\1&2\end{pmatrix}. \tag{4.25}
```

İki fark da $y_1$ ölçüsünü içerir ve bu yüzden %50 korelasyonludur. Fark kuran herkes bu matrisi hesabın sonuna kadar taşımak zorundadır ([18. bölüm](18-baselines.md)).

**Süren hatalar.** Yansıyan sinyaller ve atmosfer yavaş değiştiği için bir sonraki saniyenin hatası bu saniyeninkine benzer. Komşu hataların korelasyonu $q$, aralarında iki adım olanlarınki $q^2$ olsun ve böyle sürsün. Bu türden
çok sayıda değerin ortalamasının varyansı, $\mathbf R$ matrisinin bütün elemanları toplanıp $m^2$ sayısına bölünerek bulunur. Uzun serilerde $\mathbf R$ matrisinin her satırının toplamı
$\sigma^2(1+2q+2q^2+\dots)=\sigma^2 \frac{1+q}{1-q}$ olur. Buradan şu çıkar:

```math
\sigma_{\hat x}^2\approx\frac{\sigma^2}{m}\cdot\frac{1+q}{1-q}. \tag{4.26}
```

Tipik sayılarla bir örnek: korelasyon süresi 100 s olan ve her saniye ölçülen bir hatada $q=e^{-0.01}=0.990$, $(1+q)/(1-q)$ çarpanı da 200 olur. Bir saatin 3600 ölçüsü, 18 bağımsız ölçü kadar değerlidir. Bunları bağımsız sayarsak
kestirim pek zarar görmez, ama hesaplanan standart sapma $\sqrt{200}=14$ kat küçük çıkar.

GNSS sonuçlarının standart sapmalarının gerçekçi olmayacak kadar küçük çıkmasının en sık nedeni budur ([Schön ve Brunner, 2008][schon-brunner-2008]). Residual'lar bizi uyarmaz, çünkü yavaş hatalar bilinmeyenlere geçer. Aşağıdaki
simülasyon bunu gösteriyor: bir saatlik verinin ortalaması, birçok kez yinelenerek.

```python
rng = np.random.default_rng(4)
m, sigma, q = 3600, 1.0, np.exp(-1 / 100.0)
means, factors = [], []
for _ in range(400):
    noise = rng.normal(size=m) * sigma * np.sqrt(1 - q**2)
    e = np.empty(m)
    e[0] = rng.normal() * sigma
    for k in range(1, m):
        e[k] = q * e[k - 1] + noise[k]
    means.append(e.mean())
    factors.append(e.var(ddof=1) / sigma**2)
print(f"computed as if independent: {sigma / np.sqrt(m):.3f} m")
print(f"real scatter of the mean  : {np.std(means):.3f} m")
print(f"formula (4.26)            : {sigma * np.sqrt((1 + q) / (1 - q) / m):.3f} m")
print(f"mean variance factor      : {np.mean(factors):.2f}")
```

```text
computed as if independent: 0.017 m
real scatter of the mean  : 0.222 m
formula (4.26)            : 0.236 m
mean variance factor      : 0.96
```

Belirsizlik bir büyüklük mertebesi yanlış olduğu hâlde varyans faktörü 1'e yakın kalıyor. Bunu ancak bağımsız bir tekrar, örneğin başka bir günde yapılan ölçü, ya da başka bazlarla yapılan bir kontrol ([22. bölüm](22-network-adjustment.md)) ortaya çıkarır.

**İşe yarayan bir standart sapma.** Konumu bilinen çok sayıda oturum varsa eksik kalan kısım ölçülebilir. pygnsslab ile yapılan statik PPP'de 36 istasyonun hataları, hesaplanan standart sapmalarla karşılaştırıldı. Bir saatlik oturumlarda hatalar
bunların iki ile dört katı, bütün bir günde dört ile dokuz katı çıktı. Demek ki kovaryans matrisi, her oturum uzunluğu için aynı olan tek bir çarpanla düzeltilemez: bazı hatalar dakikalarca, bazıları saatlerce sürer. İki terim ikisini de anlatır:

```math
\sigma^2_{\text{gerçekçi}}=\frac{\tau}{\Delta t}\,\sigma^2_{\text{formal}}+\frac{s^2}{1+T/T_0},\qquad \tau=150\ \text{s},\quad T_0=11\ \text{h} .
```

Birinci terim (4.26) eşitliğinin basit bir biçimidir: epok aralığı $\Delta t$ ise $\tau$ süresi içindeki $\tau/\Delta t$ ölçünün hepsi bir tek ölçü sayılır. İkinci terim troposferin, yörüngelerin ve saatlerin yavaş hatalarını içerir; doğu, kuzey ve yükseklikte $s=2.1$, 3.4 ve
6.4 mm'dir. Oturumun uzunluğu $T$ arttıkça küçülür, ama yavaş. Bir gün için $s$ yerine $s/\sqrt{1+24/11}=0.56\,s$, yani 1.2, 1.9 ve 3.6 mm gelir; formal değerler ise 0.2 ile 1 mm arasındadır.

Bu beş sayı bazı istasyon ve günlerle seçildi, başkalarıyla sınandı. Sınamada 1 ile 24 saat arasındaki oturumların hataları $\sigma_{\text{gerçekçi}}$ değerinin 0.6 ile 1.2 katıydı (RMS) ve %89 ile %99'u iki standart sapmanın içinde kaldı; normal dağılımda %95 bekleriz. Formül,
duran iyi antenleri ve yalnızca bu programı anlatır. Aynı formül [16. bölümdeki](16-uncombined-ppp.md) uncombined hesap motorunda tutmadı. Böyle bir model sayılara dökülmüş deneyimdir, doğa yasası değil: programı, anteni ya da yeri değiştiren onu yeniden sınamalıdır.

## 4.9 Doğrusal olmayan problemler

Alıcı ile uydu arasındaki uzaklık bir kareköktür, koordinatların doğrusal bir fonksiyonu değildir. Modelin yerine teğetini koyuyoruz. $\mathbf y=\mathbf f(\mathbf x)+\mathbf e$ ve $\mathbf x_0$ bir yaklaşık değer olsun. Taylor serisi
(ek A), $\mathbf x=\mathbf x_0+\Delta\mathbf x$ ile şunu verir:

```math
\mathbf f(\mathbf x_0+\Delta\mathbf x)\approx\mathbf f(\mathbf x_0)+\mathbf A\,\Delta\mathbf x,\qquad \mathbf A=\left.\frac{\partial\mathbf f}{\partial\mathbf x}\right|_{\mathbf x_0}. \tag{4.27}
```

Yeni "ölçüler", **ölçülen eksi hesaplanan** (observed minus computed) farklarıdır, $\Delta\mathbf y=\mathbf y-\mathbf f(\mathbf x_0)$. Yeni bilinmeyenler de $\Delta\mathbf x$ düzeltmeleridir:

```math
\Delta\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\,(\mathbf y-\mathbf f(\mathbf x_0)),\qquad \mathbf x_1=\mathbf x_0+\Delta\hat{\mathbf x}. \tag{4.28}
```

Teğet eğrinin kendisi olmadığı için $\mathbf x_1$ henüz çözüm değildir. Onu yeni yaklaşık değer olarak alır ve düzeltme ihmal edilecek kadar küçülene dek yineleriz. Buna *Gauss-Newton yöntemi* denir
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm).

**Uzaklık.** $\rho=\lVert\mathbf r^s-\mathbf r_r\rVert$ ile, alıcının birinci koordinatına göre türev şöyledir:

```math
\frac{\partial\rho}{\partial x_r}=\frac{\partial}{\partial x_r}\sqrt{(x^s-x_r)^2+(y^s-y_r)^2+(z^s-z_r)^2}=-\frac{x^s-x_r}{\rho}=-u_x . \tag{4.29}
```

Tasarım matrisinin konuma ait satırı $-\mathbf u^\top$ olur, yani uyduya doğru birim vektörün eksi işaretlisi. Alıcı uyduya doğru hareket ederse uzaklık kısalır. Metre birimindeki alıcı saat hatası için eleman
$+1$ olur. Demek ki bir pseudorange'in satırı $(-u_x,\ -u_y,\ -u_z,\ 1)$ biçimindedir.

**Ne kadar hızlı yakınsar?** (4.27) eşitliğinin ihmal ettiği terim ikinci derecedendir. Alıcıyı bakış doğrultusuna dik yönde $d$ kadar kaydırmak uzaklığı $\sqrt{\rho^2+d^2}-\rho\approx d^2/(2\rho)$ kadar değiştirir.
$\rho\approx2\times10^7$ m iken yaklaşık konumdaki 100 km hatadan geriye $10^{10}/(4\times10^7)=250$ m dolayında bir hata kalır, bir sonraki adımdan sonra da $250^2/(4\times10^7)=1.6$ mm. Doğru basamakların sayısı her adımda
kabaca ikiye katlanır. Uydular çok uzakta olduğundan problem GNSS'te neredeyse doğrusaldır. Dünya'nın merkezi bile başlangıç olarak yeterlidir.

Aşağıdaki örnek, simülasyonla üretilmiş uydularla yerel bir sistemde (doğu, kuzey, yukarı) konum hesaplıyor. Başlangıç değeri 360 km hatalı.

```python
def satellites(azimuth, elevation, radius=26_560e3, earth=6_371e3):
    """Positions [m] of satellites above a station in the origin."""
    a, e = np.radians(azimuth), np.radians(elevation)
    distance = np.sqrt(radius**2 - (earth * np.cos(e))**2) - earth * np.sin(e)
    return distance[:, None] * np.column_stack([np.cos(e) * np.sin(a), np.cos(e) * np.cos(a), np.sin(e)])


azimuth = np.array([25.0, 80.0, 130.0, 170.0, 215.0, 260.0, 310.0, 350.0])
elevation = np.array([62.0, 18.0, 41.0, 12.0, 55.0, 27.0, 35.0, 15.0])
sat = satellites(azimuth, elevation)
truth = np.array([200e3, -300e3, 1e3])           # position [m]
clock = 90e3                                     # clock error times c [m]
rho = np.linalg.norm(sat - truth, axis=1)
sin_el = (sat - truth)[:, 2] / rho
sigma_p = 0.5 / sin_el                           # low satellites are less accurate
rng = np.random.default_rng(9)
pr = rho + clock + sigma_p * rng.normal(size=8)
W = np.diag(1 / sigma_p**2)

x = np.zeros(4)
for step in range(1, 6):
    d = sat - x[:3]
    r0 = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / r0[:, None], np.ones(8)])
    omc = pr - (r0 + x[3])                       # observed minus computed
    dx = np.linalg.solve(A.T @ W @ A, A.T @ W @ omc)
    x = x + dx
    print(f"step {step}: correction {np.linalg.norm(dx[:3]):14.6f} m, error {np.linalg.norm(x[:3] - truth):12.4f} m")
Qx = np.linalg.inv(A.T @ W @ A)
v = pr - (np.linalg.norm(sat - x[:3], axis=1) + x[3])
print("error E N U clock [m]    ", (x - np.append(truth, clock)).round(2))
print("standard deviations [m]  ", np.sqrt(np.diag(Qx)).round(2))
print("variance factor          ", round(v @ W @ v / (8 - 4), 2))
```

```text
step 1: correction  360581.915386 m, error    3219.0648 m
step 2: correction    3219.407356 m, error       0.9047 m
step 3: correction       0.249769 m, error       0.8413 m
step 4: correction       0.000000 m, error       0.8413 m
step 5: correction       0.000000 m, error       0.8413 m
error E N U clock [m]     [ 0.81  0.15  0.16 -0.03]
standard deviations [m]   [0.64 0.65 1.66 1.22]
variance factor           0.96
```

Üç adımdan sonra düzeltme gürültünün çok altına inmiştir. Geriye kalan hata ölçülerin gürültüsünden gelir ve standart sapmalar büyüklüğündedir. Doğruluğu en düşük olanlar yükseklik ile saattir; nedenini
[13. bölüm](13-single-point-positioning.md) açıklıyor.

İki not. Ağırlıklar, atmosfer gecikmeleri ve uydu seçimi de konuma bağlıdır; bu yüzden her adımda yeniden hesaplanırlar. Ayrıca doğrusal olmayan bir problemin birden çok minimumu olabilir. Uydular çok yukarımızda
olduğu ve hesap Dünya'nın üstünde ya da içinde başladığı sürece bu, uzaklık ölçülerinde sorun çıkarmaz.

## 4.10 Rank eksikliği, datum ve koşullar

İki farklı bilinmeyen takımı ölçüleri aynı derecede iyi açıklıyorsa hiçbir hesap ikisi arasında karar veremez. O zaman bir $\mathbf d\ne\mathbf 0$ için $\mathbf A\mathbf d=\mathbf 0$ olur, $\mathbf N$ matrisi tekildir ve tersi
yoktur. Bunun iki türü vardır.

*Yetersiz bilgi.* Üç uydu bir konum vermez. Daha çok ölçü bu durumda işe yarar.

*Eksik referans.* Aynı türden ne kadar ölçü eklenirse eklensin işe yaramaz. Üç nokta arasındaki yükseklik farkları buna örnektir:

```math
\begin{aligned} y_1&=h_2-h_1\\ y_2&=h_3-h_2\\ y_3&=h_3-h_1\end{aligned}\qquad
\mathbf A=\begin{pmatrix}-1&1&0\\0&-1&1\\-1&0&1\end{pmatrix},\qquad
\mathbf N=\mathbf A^\top\mathbf A=\begin{pmatrix}2&-1&-1\\-1&2&-1\\-1&-1&2\end{pmatrix}. \tag{4.30}
```

Bütün yüksekliklere aynı sayıyı eklersek hiçbir fark değişmez: $\mathbf A(1,1,1)^\top=\mathbf 0$. $\mathbf A$ matrisinin rankı 3 değil 2'dir. GNSS'te aynı durum saatlerde ortaya çıkar. Bütün alıcı ve uydu saatlerine bir
saniye eklemek hiçbir ölçüyü değiştirmez; bu yüzden saatlerden biri referans olmak zorundadır ([Odijk vd., 2016][odijk-2016]). Eksik olan şeye **datum** denir.

**Eksikliği gidermek.** Eksiklik ne kadarsa o kadar ek ifade gerekir, burada bir tane.

1. *Bir bilinmeyeni sabitlemek*, örneğin $h_1=0$: sütunu silinir.
2. *Sanal ölçü (pseudo-observation) eklemek*, yani ölçü gibi işlenen bir denklem yazmak: standart sapması $\sigma_h$ olan $h_1=100.00$ m. Bu, ağırlığı $1/\sigma_h^2$ olan bir $(1,0,0)$ satırı daha ekler. Küçük bir $\sigma_h$ sabitleme
   etkisi yapar.
3. *Birkaç bilinmeyene birden konan bir koşul*, örneğin $h_1+h_2+h_3=0$. Hiçbir nokta kayırılmaz.

Yalnız gerektiği kadar, yani en az sayıda ifade kullanılırsa residual'lar ve bütün *kestirilebilir* (estimable) büyüklükler, burada yükseklik farkları, üç durumda da aynı çıkar; çünkü her çözüm ölçüleri aynı derecede iyi açıklar. Yalnız
mutlak yükseklikler ve onların kovaryansları farklıdır. Gerekenden fazla ifade verirsek bunlar ölçülerle çelişebilir ve ağın şekli bozulur. [22. bölüm](22-network-adjustment.md) buradan devam ediyor.

**Kesin koşullar.** $\mathbf C\mathbf x=\mathbf c$ eşitliğinin tam olarak sağlanması istensin. (4.6) ifadesinin bir yan koşul altındaki minimumu, Lagrange çarpanları $\mathbf k$ ile bulunur:
$\Omega(\mathbf x)+2\mathbf k^\top(\mathbf C\mathbf x-\mathbf c)$ ifadesini $\mathbf x$ ve $\mathbf k$ değişkenlerine göre en küçük yaparız. Türevler şunu verir:

```math
\begin{pmatrix}\mathbf N&\mathbf C^\top\\\mathbf C&\mathbf 0\end{pmatrix}\begin{pmatrix}\hat{\mathbf x}\\\mathbf k\end{pmatrix}=\begin{pmatrix}\mathbf b\\\mathbf c\end{pmatrix}. \tag{4.31}
```

**Sanal ölçüler bir hileden fazlasıdır.** Ölçmelerin dışında bildiğimiz her şeyi hesaba onlar katar: havadaki su buharından gelen gecikme 10 cm'dir, 30 cm eksik ya da fazla olabilir; iyonosfer haritasından alınan bir gecikmenin
doğruluğu 50 cm'dir; duran bir alıcı hareket etmez. Bu tür her ifade $\mathbf A$ içinde bir satır, $\mathbf y$ içinde bir değer ve $\mathbf R$ içinde bir varyanstır. İfade yanlışsa ya da varyansı fazla küçükse, her yanlış ölçü gibi sonuca
zarar verir.

## 4.11 Bizi ilgilendirmeyen bilinmeyenler

Alıcı saatinin her epokta yeni bir değeri vardır. 2880 epokluk bir günde 2880 saat bilinmeyeni bulunur, oysa öğrenmek istediklerimiz yalnız birkaç tanedir. Bu tür *nuisance parameter'lar* (istenmeyen parametreler), normal denklemler
çözülmeden önce bu denklemlerden çıkarılabilir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm).

Bilinmeyenleri $\mathbf x_1$ (çıkarılacaklar) ve $\mathbf x_2$ (istenenler) diye ikiye ayıralım:

```math
\begin{aligned}\mathbf N_{11}\hat{\mathbf x}_1+\mathbf N_{12}\hat{\mathbf x}_2&=\mathbf b_1\\ \mathbf N_{21}\hat{\mathbf x}_1+\mathbf N_{22}\hat{\mathbf x}_2&=\mathbf b_2\end{aligned}
```

Birinci satırdan $\hat{\mathbf x}_1=\mathbf N_{11}^{-1}(\mathbf b_1-\mathbf N_{12}\hat{\mathbf x}_2)$ bulunur. Bunu ikinci satıra koyuyoruz:

```math
(\mathbf N_{22}-\mathbf N_{21}\mathbf N_{11}^{-1}\mathbf N_{12})\,\hat{\mathbf x}_2=\mathbf b_2-\mathbf N_{21}\mathbf N_{11}^{-1}\mathbf b_1 . \tag{4.32}
```

Bunlara *indirgenmiş normal denklemler* denir. $\hat{\mathbf x}_2$ çözümü tam sistemin çözümüyle tıpatıp aynıdır; indirgenmiş matrisin tersi de onun kovaryansıdır. Çıkarılan terim ödenen bedeldir: bilginin bir bölümü
$\mathbf x_1$ için harcanmıştır.

**Tek bir epokun saati.** Bir epokun ölçüleri $\mathbf y=\mathbf G\mathbf x_2+\mathbf 1 x_1+\mathbf e$ olsun; burada $\mathbf 1$ birlerden oluşan bir sütun, $x_1$ saat hatasıdır. O zaman
$\mathbf N_{11}=\mathbf 1^\top\mathbf W\mathbf 1=\sum w_i$ olur ve (4.32) şu biçime girer:

```math
\mathbf G^\top\mathbf M\mathbf G\,\hat{\mathbf x}_2=\mathbf G^\top\mathbf M\mathbf y,\qquad \mathbf M=\mathbf W-\mathbf W\mathbf 1\,(\mathbf 1^\top\mathbf W\mathbf 1)^{-1}\,\mathbf 1^\top\mathbf W . \tag{4.33}
```

Köşegen ağırlıklarda $\mathbf M$ matrisinin anlamı basittir: $\mathbf G$ matrisinin her sütunundan ve $\mathbf y$ vektöründen ağırlıklı ortalama çıkarılır. Uydularda ortak olan ne varsa saat alır.

**Fark almak da aynı işi görür.** Saatten kurtulmanın bir başka yolu, bir uydunun ölçülerini ötekilerinkinden çıkarmaktır. $\mathbf D$, birbirinden bağımsız $m-1$ satırı olan ve $\mathbf D\mathbf 1=\mathbf 0$ eşitliğini sağlayan herhangi
bir matris olsun. $\mathbf D\mathbf y$ farklarında saat yoktur; kovaryansları $\mathbf D\mathbf R\mathbf D^\top$ olur. Bu farklarla yapılan en küçük kareler hesabı şu matrisi kullanır:

```math
\mathbf M'=\mathbf D^\top(\mathbf D\mathbf R\mathbf D^\top)^{-1}\mathbf D . \tag{4.34}
```

**Sav:** $\mathbf W=\mathbf R^{-1}$ ise $\mathbf M'=\mathbf M$ olur. *Kanıt.* İki matrisi de soldan ve sağdan $\mathbf R^{1/2}$ ile çarpıyoruz ve iki izdüşüm elde ediyoruz. $\mathbf R^{1/2}\mathbf M'\mathbf R^{1/2}$,
$\mathbf R^{1/2}\mathbf D^\top$ matrisinin sütunlarının gerdiği uzaya dik izdüşümdür; bu uzay $m-1$ boyutludur. $\mathbf a=\mathbf R^{-1/2}\mathbf 1$ olmak üzere
$\mathbf R^{1/2}\mathbf M\mathbf R^{1/2}=\mathbf I-\mathbf a(\mathbf a^\top\mathbf a)^{-1}\mathbf a^\top$, $\mathbf a$ vektörüne dik olan her şeyin uzayına izdüşümdür; o da $m-1$ boyutludur. Birinci uzay $\mathbf a$ vektörüne diktir, çünkü
$(\mathbf R^{1/2}\mathbf D^\top)^\top\mathbf a=\mathbf D\mathbf R^{1/2}\mathbf R^{-1/2}\mathbf 1=\mathbf D\mathbf 1=\mathbf 0$. Boyutları aynı olan ve biri ötekinin içinde bulunan iki uzay eşittir. Öyleyse izdüşümler de eşittir. $\square$

Demek ki saati her epokta kestirmek ile fark kurmak aynı konumları verir ([Kouba, 2015][kouba-2015], 3. kısım), *yeter ki* farkların korelasyonları hesaba katılsın. Hangi uydunun referans olduğu önemli değildir. Farkı alınmış ölçülerle mi yoksa farkı
alınmamış ölçülerle mi çalışmanın daha iyi olduğu tartışması, sonunda bir kolaylık sorusuna iner.

```python
G = A[:, :3]                                      # position part of the last design matrix
one = np.ones((8, 1))
R = np.diag(sigma_p**2)
W = np.linalg.inv(R)

full = np.linalg.inv(np.hstack([G, one]).T @ W @ np.hstack([G, one]))[:3, :3]
M = W - W @ one @ np.linalg.inv(one.T @ W @ one) @ one.T @ W
D = np.hstack([-np.ones((7, 1)), np.eye(7)])      # satellite 1 is the reference
M_diff = D.T @ np.linalg.inv(D @ R @ D.T) @ D
M_wrong = D.T @ np.linalg.inv(np.diag(np.diag(D @ R @ D.T))) @ D      # correlations forgotten
for name, m_ in (("clock reduced", M), ("differences", M_diff), ("differences, no correlations", M_wrong)):
    print(f"{name:29s}", np.sqrt(np.diag(np.linalg.inv(G.T @ m_ @ G))).round(4))
print("full system                  ", np.sqrt(np.diag(full)).round(4))
S = np.linalg.inv(G.T @ M_wrong @ G)
real = S @ G.T @ M_wrong @ R @ M_wrong @ G @ S    # equation (4.13)
print("no correlations, in reality  ", np.sqrt(np.diag(real)).round(4))
```

```text
clock reduced                 [0.6419 0.6531 1.663 ]
differences                   [0.6419 0.6531 1.663 ]
differences, no correlations  [0.7348 0.6811 1.6028]
full system                   [0.6419 0.6531 1.663 ]
no correlations, in reality   [0.6517 0.6625 1.7164]
```

İlk iki satır ile tam sistemin satırı bütün basamaklarda uyuşuyor. Korelasyonlar unutulursa iki şey ters gider. Son satırın gösterdiği gibi konum artık en iyi konum değildir. Ayrıca hesaplanan standart sapmalar yanlıştır: yüksekliğin doğruluğu
azaldığı hâlde standart sapması eskisinden küçük çıkar.

## 4.12 Ölçüleri birbiri ardına eklemek

Ölçüler zaman içinde gelir. Hepsini saklayıp her seferinde baştan mı çözmeliyiz? Hayır. Birbirinden bağımsız ölçü grupları normal denklemlerde düpedüz toplanır. $k$ numaralı grubun matrisleri $\mathbf A_k$, $\mathbf R_k$, $\mathbf y_k$ ise:

```math
\mathbf N_k=\mathbf N_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf A_k,\qquad \mathbf b_k=\mathbf b_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf y_k . \tag{4.35}
```

Bu zaten ardışık bir yöntemdir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 22. bölüm). Çözümü her gruptan sonra istiyorsak doğrudan $\hat{\mathbf x}$ ve $\mathbf Q=\mathbf N^{-1}$ ile çalışmak daha iyidir.
$\mathbf b_k=\mathbf N_k\hat{\mathbf x}_k$ ve $\mathbf b_{k-1}=\mathbf N_{k-1}\hat{\mathbf x}_{k-1}$ yazıyoruz:

```math
\mathbf N_k\hat{\mathbf x}_k=\mathbf N_{k-1}\hat{\mathbf x}_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf y_k
=(\mathbf N_k-\mathbf A_k^\top\mathbf R_k^{-1}\mathbf A_k)\hat{\mathbf x}_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf y_k .
```

$\mathbf Q_k=\mathbf N_k^{-1}$ ile çarpmak *güncelleme biçimini* verir:

```math
\hat{\mathbf x}_k=\hat{\mathbf x}_{k-1}+\mathbf K_k(\mathbf y_k-\mathbf A_k\hat{\mathbf x}_{k-1}),\qquad \mathbf K_k=\mathbf Q_k\mathbf A_k^\top\mathbf R_k^{-1} . \tag{4.36}
```

Yeni kestirim = eski kestirim + **kazanç** (gain) çarpı (ölçü eksi öngörü). $\mathbf N_k$ matrisinin tersini almaktan kaçınmak için kazancı başka biçimde yazıyoruz. Çarpımı açarak doğrulanabilen bir özdeşlikten yola çıkıyoruz:

```math
\mathbf A^\top\mathbf R^{-1}(\mathbf A\mathbf Q_{k-1}\mathbf A^\top+\mathbf R)=(\mathbf A^\top\mathbf R^{-1}\mathbf A+\mathbf Q_{k-1}^{-1})\,\mathbf Q_{k-1}\mathbf A^\top=\mathbf Q_k^{-1}\mathbf Q_{k-1}\mathbf A^\top .
```

Soldan $\mathbf Q_k$ ile, sağdan da parantezin tersiyle çarpıyoruz:

```math
\mathbf K_k=\mathbf Q_{k-1}\mathbf A_k^\top(\mathbf A_k\mathbf Q_{k-1}\mathbf A_k^\top+\mathbf R_k)^{-1}. \tag{4.37}
```

Tersi alınacak matris artık bilinmeyenlerin değil, *yeni ölçülerin* sayısı kadar büyüktür. Kovaryans için $\mathbf Q_k^{-1}=\mathbf Q_{k-1}^{-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf A_k$ eşitliğini soldan $\mathbf Q_k$, sağdan
$\mathbf Q_{k-1}$ ile çarpıyoruz:

```math
\mathbf Q_{k-1}=\mathbf Q_k+\mathbf K_k\mathbf A_k\mathbf Q_{k-1}\quad\Rightarrow\quad \mathbf Q_k=(\mathbf I-\mathbf K_k\mathbf A_k)\,\mathbf Q_{k-1}. \tag{4.38}
```

(4.37) burada yerine konunca *matris tersi lemmasını* (matrix inversion lemma) kanıtlamış oluruz:

```math
(\mathbf Q^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}=\mathbf Q-\mathbf Q\mathbf A^\top(\mathbf A\mathbf Q\mathbf A^\top+\mathbf R)^{-1}\mathbf A\mathbf Q . \tag{4.39}
```

(4.36) ile (4.38) arasındaki denklemler Kalman filtresinin güncellemesidir. Filtre için yalnız bir şey eksiktir: bilinmeyenler iki epok arasında değişebilmelidir. Bu, 5. bölümün konusudur.

Bunu saat örneğiyle, karşılaştırmaları birbiri ardına ekleyerek deniyoruz. Başlangıç "hiçbir şey bilmiyoruz" durumudur, yani çok büyük bir kovaryans.

```python
x, Q = np.zeros(2), np.eye(2) * 1e8               # sigma 10 km and 10 km/min
for tk, yk in zip(t, y):
    a = np.array([[1.0, tk]])
    K = Q @ a.T / (a @ Q @ a.T + 1.0)
    x = x + (K * (yk - a @ x)).ravel()
    Q = Q - K @ a @ Q
    print(f"after t = {tk:.0f}: offset {x[0]:6.3f}, drift {x[1]:6.3f}, sigma {Q[0, 0]**0.5:.2f} and {Q[1, 1]**0.5:.2f}")
```

```text
after t = 0: offset  3.000, drift  0.000, sigma 1.00 and 10000.00
after t = 1: offset  3.000, drift  2.000, sigma 1.00 and 1.41
after t = 2: offset  3.167, drift  1.500, sigma 0.91 and 0.71
after t = 3: offset  2.700, drift  2.200, sigma 0.84 and 0.45
```

Son karşılaştırmadan sonra 4.4 kısmının sonucunu buluyoruz. İlkinden sonra yalnız offset belirlenmiştir.

## 4.13 Uygulamada ağırlıklar: yükseklik açısı

Ufka yakın uyduların sinyalleri daha kötüdür. Anten onları daha düşük kazançla alır, yerden gelen yansımalar güçlüdür ve atmosfer modelinin hataları daha uzun yol yüzünden çarpılarak büyür. Düz bir tabakadan geçen yol, düşey yolun
$1/\sin E$ katıdır. Bu da şu ağırlıklandırmayı akla getirir:

```math
\sigma(E)=\frac{\sigma}{\sin E}\qquad\text{veya}\qquad \sigma(E)=\sqrt{a^2+\frac{b^2}{\sin^2E}} . \tag{4.40}
```

İkinci formülde hatanın bir bölümü yükseklik açısına bağlı değildir (alıcının gürültüsü), öteki bölümü ufka doğru büyür. $a=b=\sigma$ alınırsa formül $\sigma\sqrt{1+1/\sin^2E}$ olur. Değerler, $\sigma$ birim alınarak:

| yükseklik açısı | 90° | 60° | 45° | 30° | 20° | 10° | 5° |
|---|---|---|---|---|---|---|---|
| $1/\sin E$ | 1.00 | 1.15 | 1.41 | 2.00 | 2.92 | 5.76 | 11.47 |
| $\sqrt{1+1/\sin^2E}$ | 1.41 | 1.53 | 1.73 | 2.24 | 3.09 | 5.84 | 11.52 |

![İki model için yükseklik açısının fonksiyonu olarak standart sapma, ayrıca ağırlık](figures/ch04-weights.svg)

*Şekil 4.3. (4.40) eşitliğinin iki modeli: solda zenite göre standart sapma, sağda zenite göre ağırlık. 10° yükseklik açısındaki bir uydunun ağırlığı, zenitteki uydunun ağırlığının yalnız %3 ile %6'sı arasındadır.*

İkinci bilgi kaynağı **sinyal gücüdür**: alıcının logaritmik dB-Hz biriminde kaydettiği taşıyıcı-gürültü yoğunluk oranı $C/N_0$ ([6. bölüm](06-signals.md)). Bir tracking loop'un gürültüsü sinyalin genliği arttıkça azalır
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 14. bölüm), yani $10^{-(C/N_0)/20}$ gibi değişir. Altı desibel daha az sinyal iki kat gürültü demektir. İyi bilinen bir model varyansı $10^{-(C/N_0)/10}$ ile orantılı alır
([Hartinger ve Brunner, 1999][hartinger-brunner-1999]). Yazılım yukarıdaki biçimin aynısını kullanır; içindeki 50 dB-Hz sabiti bizim seçimimizdir:

```math
\sigma(C/N_0)=\sigma\sqrt{1+10^{\,(50-C/N_0)/10}} . \tag{4.41}
```

Üçüncü yol, bir uydunun o ana kadar gösterdiği hatalara bakmaktır; örneğin kod ile fazın, içinde kod hatasından başka bir şey kalmayan bir kombinasyonunda ([14. bölüm](14-data-quality.md)). Ağırlıklar o zaman veriyi izler. Kulağa çekici gelir, ama
her zaman daha iyi değildir: ağırlıklar böylece, yargılaması gereken hataların kendisine bağlı olur.

**Kod ile fazın karşılaştırması.** Kodun gürültüsü birkaç desimetre, fazınki birkaç milimetredir. $\sigma_P=0.3$ m ve $\sigma_L=0.003$ m ile ağırlık oranı $1:10\ 000$ olur. Faz, belirleyebildiği her şeyde ağır basar. Kod, fazın söyleyemediği şey için,
yani mutlak uzaklık için gereklidir ([6. bölüm](06-signals.md)).

**Kombinasyonlar.** Standart sapmaları aynı olan iki ölçü $\alpha y_1+\beta y_2$ biçiminde birleştirilirse standart sapma $\sqrt{\alpha^2+\beta^2}$ kat büyür. İyonosferi iki GPS frekansıyla yok eden kombinasyonda bu çarpan 2.98 olur
([8. bölüm](08-observation-equations.md)).

## 4.14 Hatalı ölçüleri bulmak

**Global test.** Model doğruysa (4.21) eşitliğindeki $\Omega$ büyüklüğünün dağılımı bellidir ([Koch, 1999][koch-1999], 4. bölüm). $\hat\sigma_0^2$, rastlantıyla durumların yalnız %5'inde (ya da iki yanda %2.5'er) aşılan sınırı aşıyorsa bir
yanlışlık vardır. Test yanlışın ne olduğunu söylemez.

**Tek bir residual'ın testi.** Modelin doğru olduğu varsayımı altında $\hat v_i$ residual'ının ortalaması sıfır, varyansı $(\mathbf Q_{\hat v})_{ii}$ olur. *Standartlaştırılmış residual* şöyle tanımlanır:

```math
w_i=\frac{\hat v_i}{\sqrt{(\mathbf Q_{\hat v})_{ii}}}=\frac{\hat v_i}{\sigma_i\sqrt{r_i}} \tag{4.42}
```

Bu, standart normal dağılımlı bir sayıdır (ikinci biçim bağımsız ölçüler için geçerlidir; $w_i$ alışılmış simgedir, burada ağırlık değildir). Mutlak değerin rastlantıyla 3.29'u aşması binde bir görülür. Buna *w-testi* denir ([Baarda, 1968][baarda-1968]).
Bağımsız ölçülerde, yalnız bu tek ölçünün hatalı olduğu hipotezine karşı en güçlü test budur. $\sqrt{r_i}$ ile bölmeye dikkat edin: bir residual ölçünün standart sapmasıyla değil, ondan daha küçük olan kendi standart sapmasıyla karşılaştırılmalıdır.

Doğruluğun genel düzeyi bilinmiyorsa ayrıca $\hat\sigma_0$ ile bölünür. Sonuç artık normal dağılımlı değildir, çünkü şüpheli residual $\hat\sigma_0$ içinde de vardır; alabileceği en büyük değer $\sqrt{m-n}$ olur. Bu dağılıma *tau* denir
([Pope, 1976][pope-1976]). Outlier'ın varyans faktörüne karışmasının nasıl önlendiğini [22. bölüm](22-network-adjustment.md) gösteriyor.

**Bir hata bulunabilmek için ne kadar büyük olmalıdır?** $i$ numaralı ölçüdeki bir $\nabla$ hatası, o ölçünün residual'ını $r_i\nabla$, dolayısıyla $w_i$ değerini $\nabla\sqrt{r_i}/\sigma_i$ kadar kaydırır. Kayma $\delta_0=3.29+0.84=4.13$ ise test hatayı
%80 olasılıkla bulur; bu sayı, sınır ile normal dağılımlı bir değişkenin %20 olasılıkla aştığı değerin toplamıdır. **Bulunabilen en küçük hata** ([Baarda, 1968][baarda-1968];
[Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 24. bölüm) şöyledir:

```math
\nabla_i=\delta_0\,\frac{\sigma_i}{\sqrt{r_i}} . \tag{4.43}
```

Bu formülle ağlar, daha hiçbir şey ölçülmeden tasarlanabilir. $r_i=0.5$ için sonuç $5.8 \sigma_i$, $r_i=0.04$ için ise $21 \sigma_i$ olur. $r_i=0$ ise ölçü hiç kontrol edilmiyordur. Böyle fark edilmeyen bir hatanın bilinmeyenlere etkisi
$\mathbf Q_{\hat x}\mathbf A^\top\mathbf W\mathbf c_i\nabla_i$ olur; burada $\mathbf c_i$, yalnız $i$ numaralı yerinde bir bulunan, geri kalanı sıfır olan bir sütundur. Buna *dış güvenilirlik* (external reliability) denir.

![Farklı redundancy sayıları için, testin bir hatayı bulma olasılığının hatanın büyüklüğüne göre değişimi](figures/ch04-power.svg)

*Şekil 4.4. Sınırı 3.29 olan w-testinin bir hatayı bulma olasılığı, hatanın büyüklüğüne bağlı olarak. Bir ölçü ne kadar az kontrol ediliyorsa (redundancy sayısı küçükse), fark edilmeden kalabilecek hata o kadar büyüktür. Noktalar (4.43)
eşitliğini gösterir.*

**İzlenecek yol.** Tek bir hatalı ölçü, çözümü kendine çektiği için ötekilerin residual'larını da bozar ([Ghilani, 2017][ghilani-2017], 21. bölüm). Bu yüzden:

1. dengeleme yapın ve bütün standartlaştırılmış residual'ları hesaplayın;
2. en büyüğü sınırı aşıyorsa bu ölçüyü, yalnız bu ölçüyü çıkarın;
3. hiçbiri sınırı aşmayana ya da redundancy tükenene kadar 1. adımdan başlayarak yineleyin.

Çıkarılmış bir ölçünün uyumsuzluğu, artık etkilemediği çözümden yeniden hesaplanabilir; o zaman hatasını neredeyse bütünüyle gösterir. Yöntem tek bir outlier'da iyi, birkaç outlier'da da genellikle iyi çalışır. Başarısız olabildiği durumlar vardır: aynı büyüklükte iki hata
birbirini destekleyebilir ve en büyük residual sağlam bir ölçüde çıkabilir. Ölçü azsa sağlamları çıkarıp hatalı olanı bıraktığı bile olur. [14. bölüm](14-data-quality.md) böyle bir durumu ve daha iyi bir arama yöntemini gösteriyor.

**Konum belirleme programları ne yapar?** Hesap epok epok ilerlediği ve binlerce epok bulunduğu için işlem basitleştirilir. Yaygın kural şudur:

```math
\text{çıkar: } i\quad\text{koşul:}\quad \frac{\lvert\hat v_i\rvert}{\sigma_i}>k\quad\text{ve}\quad\lvert\hat v_i\rvert>v_{\min}. \tag{4.44}
```

Burada residual, kendi standart sapması yerine ölçünün standart sapmasına bölünür. Bu, testi $\sqrt{r_i}$ çarpanı kadar yumuşatır; doğruluklar zaten kabaca bilindiği için bu kabul edilebilir. İkinci koşul mutlak bir alt sınırdır ve standart sapması fazla iyimser
varsayılmış sağlam ölçülerin atılmasını önler. Tek bir epokun kod ölçülerinde tipik değerler $k=5$ ve $v_{\min}=8$ m, faz kullanan bir filtrede $k=4$ ile birlikte kod için 3 m, faz için 2 ile 3 cm arasıdır.

Örnek, sekiz pseudorange'den birine 40 m hata ekliyor.

```python
bad = pr.copy()
bad[2] += 40.0
use = np.arange(8)
while True:
    # linearised at the true position: dx is then the error of the solution
    d = sat[use] - truth
    r0 = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / r0[:, None], np.ones(use.size)])
    R = np.diag(sigma_p[use]**2)
    W = np.linalg.inv(R)
    omc = bad[use] - (r0 + clock)
    Q = np.linalg.inv(A.T @ W @ A)
    dx = Q @ A.T @ W @ omc
    v = omc - A @ dx
    w = v / np.sqrt(np.diag(R - A @ Q @ A.T))
    j = int(np.argmax(np.abs(w)))
    print(f"{use.size} satellites, variance factor {v @ W @ v / (use.size - 4):.1f}, position error {np.linalg.norm(dx[:3]):.1f} m")
    print("   standardised residuals", w.round(1))
    if abs(w[j]) < 3.29:
        break
    print(f"   satellite {use[j] + 1} is left out")
    use = np.delete(use, j)
```

```text
8 satellites, variance factor 246.9, position error 25.6 m
   standardised residuals [-12.7 -20.9  31.4 -13.5 -17.5   1.7  13.6   1.4]
   satellite 3 is left out
7 satellites, variance factor 0.5, position error 1.1 m
   standardised residuals [-1.  -0.   0.1  0.9 -1.2  0.8  0.4]
```

Tek bir outlier varken birkaç standartlaştırılmış residual sınırı çok aşar; en büyüğü de hatalı ölçününkidir. O ölçü çıkarılınca hepsi küçülür.

**Robust seçenekler.** Kareler yerine, büyük residual'larda daha yavaş büyüyen bir fonksiyon en küçük yapılabilir ([Koch, 1999][koch-1999]). En uç durum mutlak değerlerin toplamıdır; tek bilinmeyen için bunun minimumu *medyandır*, yani sıralanmış değerlerin
ortadakisi. Değerlerin yarısından azı hatalı olduğu sürece medyan, kaba hataları bile görmezden gelir. Henüz hiçbir şey kontrol edilmeden bir ilk değerin gerektiği her yerde, örneğin alıcı saati için kullanılır.

## 4.15 Bilgisayarda sayılar

**Sayı hassasiyeti.** Alışılmış türden bir bilgisayar sayısı (64 bit) yaklaşık 16 basamak taşır. $2.2\times10^7$ m büyüklüğünde bir uzaklık $4\times10^{-9}$ m adımlarla saklanır, bu da yeterlidir. "Ölçülen eksi hesaplanan" farkları küçük sayılardır ve bütün
basamaklarını korurlar. Bu, doğrusallaştırılmış (4.28) biçimini kullanmak için bir başka iyi nedendir.

**Kondisyon.** Bir matrisin *koşul sayısı* (condition number), en büyük tekil değerinin en küçüğüne oranıdır. Bir sistem çözülürken bağıl hataların ne kadar büyüyebileceğini söyler; $10^{8}$ değerinde 16 basamağın sekizi yitirilebilir.
$\mathbf N=\mathbf A^\top\mathbf W\mathbf A$ matrisini kurmak koşul sayısının karesini alır. Bu sorun olursa doğrudan $\mathbf W^{1/2}\mathbf A=\mathbf Q\mathbf R$ ayrışımı yapılır ($\mathbf Q$ sütunları ortonormal, $\mathbf R$ üçgen; bunlar
*QR ayrışımının* alışılmış adlarıdır, bu kitaptaki kovaryanslar değildir) ve üçgen bir sistem çözülür. GNSS ile konum belirlemenin küçük ve iyi ölçeklenmiş sistemlerinde normal denklemler yeterlidir.

**Birimler.** Kötü kondisyonu çoğu zaman kendimiz yaratırız. Saat hatası saniye biriminde kestirilirse, $\mathbf A$ matrisinde ona ait sütun, büyüklüğü 1 dolayındaki elemanların yanında $c=3\times10^8$ değerini içerir. Metre biriminde sorun ortadan kalkar:

```python
A_m = np.column_stack([-(sat / np.linalg.norm(sat, axis=1)[:, None]), np.ones(8)])
A_s = A_m * np.array([1, 1, 1, 299_792_458.0])
for name, a in (("clock in metres ", A_m), ("clock in seconds", A_s)):
    print(f"{name}: condition of A {np.linalg.cond(a):.1e}, of the normal matrix {np.linalg.cond(a.T @ a):.1e}")
```

```text
clock in metres : condition of A 5.4e+00, of the normal matrix 2.9e+01
clock in seconds: condition of A 1.3e+09, of the normal matrix 1.6e+18
```

**Çözmek.** Bir sistemi çözmek için matris tersi hesaplanmaz; `solve` hem daha hızlı hem daha doğrudur. Tersin kovaryans olarak gerektiği yerde matris $\frac12(\mathbf Q+\mathbf Q^\top)$ ile simetrik yapılmalıdır, çünkü yuvarlama hataları simetriyi azar azar bozar.

**Çok büyük ve çok küçük ağırlıklar.** Standart sapması 1 m olan ölçülerin yanında $10^{-9}$ m standart sapmalı bir koşul ya da $10^{20}$ büyüklüğünde bir başlangıç varyansı basamak yitirtir. Probleme göre yeterince büyük ya da yeterince küçük
değerler seçin, bundan daha aşırılarını değil.

## 4.16 Sık yapılan hatalar

* **Küçük residual'ları iyi bir konumun kanıtı saymak.** Redundancy düşükse residual'lar ne olursa olsun küçük çıkar. Redundancy sıfırsa residual'lar da sıfırdır.
* **Standart sapmalara inanmak.** Bunlar $\mathbf R$ matrisindeki varsayımlardan çıkar. Hatalar zaman içinde korelasyonlu ya da sistematikse gerçek belirsizlik daha büyüktür, çoğu zaman 2 ile 10 kat arasında.
* **Bir residual'ı ölçünün standart sapmasıyla karşılaştırmak** ve redundancy sayısı küçük olan ölçülerin hatalarını gizlediğini unutmak.
* **Birden çok ölçüyü bir seferde çıkarmak.** En kötüsü çıkarıldıktan sonra ötekiler çoğu zaman tümüyle sağlamdır.
* **Fark aldıktan sonra korelasyonları unutmak.**
* **Tekil bir sistemi onarmak**, hem de neden tekil olduğunu bilmeden, köşegene küçük bir sayı ekleyerek. Bu, bütün bilinmeyenlerin sıfır olduğunu söyleyen sanal ölçüler ekler.
* **$1/\sigma^2$ yerine $1/\sigma$ ağırlıklarını kullanmak.**

## Özet

* En küçük kareler, residual'ların karelerinin ağırlıklı toplamını en küçük yapar. Çözüm $\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\mathbf y$ (4.7) olur; bu, ölçülerin modelin üretebileceği değerler üzerine izdüşümüdür.
* Doğru ağırlık, ölçülerin kovaryans matrisinin tersidir. O zaman kestirim bütün doğrusal yansız kestirimler içinde en küçük varyanslı olanıdır ve normal dağılımlı hatalarda en olası değerdir.
* Sonucun kovaryansı $\mathbf Q_{\hat x}=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}$ (4.14), residual'ların kovaryansı $\mathbf R-\mathbf A\mathbf Q_{\hat x}\mathbf A^\top$ (4.16) olur.
* Redundancy sayısı $r_i$, bir hatanın hangi payının kendi residual'ında göründüğünü söyler. Hepsinin toplamı $m-n$ olur.
* Varyans faktörü $\hat\sigma_0^2=\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}/(m-n)$ için beklenen değer 1'dir. Birçok ölçüde ortak olan hataları fark etmez.
* Doğrusal olmayan modeller yaklaşık bir değerde doğrusallaştırılır ve iterasyonla çözülür. Uydular uzakta olduğu için bu birkaç adımda yakınsar.
* Eksik datum normal denklem matrisini tekil yapar. Datum, bilinmeyenleri sabitleyerek, koşullarla ya da sanal ölçülerle verilir.
* İstenmeyen bilinmeyenler yok edilebilir. Bir epokun saatini yok etmek ile korelasyonlarını hesaba katarak fark kurmak aynı şeydir.
* Yeni ölçüler, kazanç matrisiyle birbiri ardına eklenebilir; bunu (4.36) ile (4.38) arasındaki denklemler yapar.
* Bir hata, yaklaşık $4.1 \sigma_i/\sqrt{r_i}$ değerini aşıyorsa bulunabilir. Outlier'lar teker teker çıkarılır.

## Alıştırmalar

**4.1** Bir uzunluk şerit metreyle 50.02 m ($\sigma=2$ cm), lazerle 50.005 m ($\sigma=3$ mm) ölçülüyor. Ağırlıklı ortalamayı ve standart sapmasını hesaplayın. Şerit metrenin katkısı nedir?

**4.2** Saat örneğinde $t=4$ min anındaki beşinci bir karşılaştırma 11 m veriyor. Offset, drift, residual'lar ve redundancy sayılarını elle hesaplayın.

**4.3** Tek bir büyüklüğün eşit ağırlıklı $m$ ölçüsünde her redundancy sayısının $1-1/m$ olduğunu gösterin. $m=2,\ 5,\ 20$ için bir hata, %80 olasılıkla bulunabilmek için $\sigma$ biriminde ne kadar büyük olmalıdır? $m=2$ durumu neden özeldir?

**4.4** $\mathbf W=\mathbf R^{-1}$ ise $\hat{\mathbf x}$ ile $\hat{\mathbf v}$ vektörlerinin korelasyonsuz olduğunu kanıtlayın. Bu başka ağırlıklar için de geçerli midir?

**4.5** Üç yükseklik, hepsi aynı doğrulukta olan $y_1=h_2-h_1=1.003$ m, $y_2=h_3-h_2=2.004$ m, $y_3=h_3-h_1=3.001$ m farklarıyla bağlanıyor. Yükseklikleri (a) $h_1=0$ ile, (b) $h_1+h_2+h_3=0$ ile hesaplayın. İki durumda residual'ları ve yüksekliklerin
varyanslarını karşılaştırın.

**4.6** (4.26) eşitliğini kovaryans matrisinin bütün elemanlarının toplamından çıkarın. Sonra, $\sigma=0.5$ m ve korelasyon süresi 60 s olan bir hatanın ortalamasının 5 cm doğruluğa ulaşması için bir alıcının kaç saniye ölçmesi gerektiğini bulun.

**4.7** Matris tersi lemmasını (4.39), sağ tarafı $\mathbf Q^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A$ ile çarparak kanıtlayın.

**4.8** (Bilgisayar) Konum belirleme örneğini genişletin: 2000 rastgele hata takımı üretin, konumu her seferinde hem $1/\sigma_i^2$ ağırlıklarıyla hem de eşit ağırlıklarla kestirin; ikisinin gerçek saçılmasını formal standart sapmalarla ve (4.13) ile karşılaştırın.
Bütün pseudorange'ler 3 m büyüklüğünde ortak bir ek hata taşırsa ne değişir? Ya bu ek hata $3\ \text{m}/\sin E$ ise?

## Nerede kullanılıyor

* `positioning/spp.py`: her epokta (4.28) ile iterasyonlu ağırlıklı en küçük kareler; normal denklemlerin çözümü `_lsq` içindedir. Konum 0.1 mm'den az değişince iterasyon biter. Bir kod ölçüsünün standart sapması, $0.5\ \text{m}/\max(\sin E,0.1)$ değerinin
  kombinasyonun çarpanı ve uydu sistemine özgü bir çarpanla çarpımıdır. Outlier'lar (4.44) ile, $k=5$ ve $v_{\min}=8$ m alınarak teker teker çıkarılır. Kovaryans $\max(\hat\sigma_0^2,1)$ ile ölçeklenir. Residual kendi standart sapmasına değil,
  $\sigma_i$ değerine bölünür.
* `positioning/weighting.py`: `elevation_scale`, bütün filtrelerin kullandığı $\sqrt{1+1/\sin^2E}$ fonksiyonudur; `CodeWeights` sınıfının `"signal"`, `"snr"` (4.41) ve `"adaptive"` seçenekleri kodların ağırlıklarını daha ayrıntılı belirler.
* `positioning/ppp.py`, `ppp_uc.py`, `relative.py`: 4.12 kısmındaki güncelleme biçimi; alıcı saatinin ilk değeri olarak medyan.
* `positioning/adjustment.py`: datum, varyans faktörü ve testler ([22. bölüm](22-network-adjustment.md)). `spp.py` içinde olduğu gibi kovaryanslar yalnız yukarı doğru ölçeklenir.
* Zaman korelasyonları hesap motorlarının içinde modellenmez. Bu yüzden konumların standart sapmaları genel olarak fazla küçüktür. Statik PPP için `positioning/realistic.py`, 4.8 kısmındaki iki terimi sonradan ekler (`solution.realistic_sigma()`); konum değişmez.

## Okuma önerileri

* [Koch (1999)][koch-1999], doğrusal modellerde parametre kestirimi ve hipotez testlerinin eksiksiz kuramı.
* [Ghilani (2017)][ghilani-2017], ölçme bilgisinden çok sayıda çözümlü örnek içeren ayrıntılı bir dengeleme hesabı ders kitabı.
* [Baarda (1968)][baarda-1968], jeodezik ağlarda testler ve güvenilirlik üzerine özgün çalışma.
* [Pope (1976)][pope-1976], varyans faktörü aynı verilerden kestirildiğinde residual'ların istatistiği.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017], GNSS'in kestirim yöntemlerine ilişkin bölümler içeren el kitabı.

[baarda-1968]: appendix-e-bibliography.md#baarda-1968
[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[hartinger-brunner-1999]: appendix-e-bibliography.md#hartinger-brunner-1999
[koch-1999]: appendix-e-bibliography.md#koch-1999
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[pope-1976]: appendix-e-bibliography.md#pope-1976
[schon-brunner-2008]: appendix-e-bibliography.md#schon-brunner-2008
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
