# 14. Cycle slip'ler, saat atlamaları ve outlier'lar

Taşıyıcı faz milimetre doğruluğundadır, ama yalnız alıcı çevrimleri (cycle) hatasız saydığı sürece. Alıcı bazen saymayı şaşırır. Bunu nasıl fark ederiz? Saati atlayan bir alıcıyla ve ötekilerle çelişen
ölçülerle ne yaparız? Bu bölüm [6. bölümdeki](06-signals.md) sinyallere, [8. bölümdeki](08-observation-equations.md) kombinasyonlara ve [4. bölümdeki](04-least-squares.md) residual testlerine dayanır.

## 14.1 Cycle slip nedir

Alıcı, her uydunun taşıyıcısını bir tracking loop (izleme döngüsü) içinde yeniden üretir ve izlemenin başından beri kaç çevrim geçtiğini sayar ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 14. bölüm). Faz ölçüsü, bu sayım (count) ile o andaki çevrimin kesrinin (fraction) toplamıdır:

```math
\phi(t)=\text{kesir}(t)+\text{sayım}(t)+\text{bilinmeyen başlangıç değeri}. \tag{14.1}
```

Bilinmeyen başlangıç değeri *ambiguity*'ye aittir. Döngü sinyali izlediği sürece aynı kalır. Sinyal bir ağaç ya da köprü yüzünden bir an kesilirse, zayıfsa, yansımalar veya iyonosferin küçük ölçekli yapıları onu bozarsa ya da anten güçlü biçimde ivmelenirse döngü taşıyıcıyı kaybedebilir ve bir an sonra yeniden bulabilir. Kesir hemen doğru olur. Sayım ise
tam sayıda çevrim kadar yanlıştır. Buna **cycle slip** denir.

Üç özelliği önemlidir:

* Hata tam sayıda çevrimdir; tek bir çevrim de olabilir, milyonlarca çevrim de. L1'de bir çevrim 19 cm eder.
* Hata *kalıcıdır*. Sonraki bütün ölçüler, bir sonraki slip'e kadar aynı hatayı içerir. Slip bir outlier (kaba hatalı ölçü) değil, bir atlamadır.
* İki frekanstaki slip'ler genellikle farklı sayılardır, çünkü her frekansın kendi döngüsü vardır.

Bir uydunun iki slip arasındaki ölçülerine **ark** denir. Bir ark içinde ambiguity sabittir. Slip bulmanın görevi veriyi arklara bölmektir. Çare her zaman aynı ve basittir: yeni bir arkın başında ambiguity yeni bir bilinmeyen olarak kurulur (5.6 kısmı). Kaybolan çevrimlerin sayısını belirleyip fazı *onarmak* da denenebilir. İyi veriyle bu
mümkündür, ama yanlış bir onarım yeni bir bilinmeyenden daha kötüdür.

Yapılabilecek iki hatanın bedeli farklıdır. Gözden kaçan bir slip filtreye yanlış bir değer sokar: konum santimetrelerden metrelere varan bir miktarda kayar ve bu kayma geçmez. Yanlış bir alarmın bedeli yeni bir ambiguity'dir, yani bu ambiguity yeniden bilinene kadar geçen zamandır. Aynı anda birçok uyduda yanlış alarm verilirse yakınsama sıfırdan başlar. Demek ki duyarlı bir test isteriz, ama aşırı duyarlı olmasını istemeyiz.

**Alıcının söylediği.** Birçok alıcı taşıyıcıyı kaybettiğini fark eder ve o epoku işaretler. RINEX dosyalarında *loss-of-lock indicator* (kilit kaybı göstergesi) alanının 0 numaralı biti, bir slip olabileceğini bildirir ([Romero, 2020][romero-2020]). Bu işaret yararlıdır, ama alıcıların ne kadar özenli olduğu değişir. Testin yerini tutmaz.

## 14.2 Slip neden fazın kendisinde görülmez

Bir uyduya olan uzaklık saniyede 800 m'ye kadar değişir; alıcı saati de buna kendi sürüklenmesini ekler. Faz 30 saniyede yüz bin çevrime kadar değişir. Bir çevrimlik bir atlama bunun içinde tamamen gizlenir. İçinde uzaklığın geçmediği bir büyüklüğe ihtiyacımız var. Bunu elde etmenin üç yolu vardır:

1. **İki frekansı birleştirmek.** İki frekansta aynı olan her şey (uzaklık, saatler, troposfer) farkta yok olur ([Blewitt, 1990][blewitt-1990]). 14.3 kısmından 14.5 kısmına kadar bunu anlatacağız.
2. **Kod ile fazı birleştirmek.** Kodda slip olmaz. Desimetreler düzeyindeki gürültüsü ise testi büyük slip'lerle sınırlar.
3. **Uyduları karşılaştırmak.** Saat hepsinde ortaktır, konum da bilinen bir biçimde etki eder. Bu düzene uymayan şey bir slip'tir (14.6 kısmı).

## 14.3 Geometry-free kombinasyon

Gösterimi 8. bölümden alırsak iki frekanstaki fazlar metre cinsinden şöyledir:

```math
\begin{aligned} L_1&=\tilde\rho-I+A_1\\ L_2&=\tilde\rho-\mu_2I+A_2\end{aligned} \tag{14.2}
```

Burada $\tilde\rho$ frekansa bağlı olmayan her şeyi (uzaklık, saatler, troposfer) içerir, $I$ birinci frekanstaki iyonosfer gecikmesi, $\mu_2=(f_1/f_2)^2$, $A_j$ de metre cinsinden ambiguity'lerdir. İki fazın farkı **geometry-free kombinasyondur**:

```math
L_{GF}=L_1-L_2=(\mu_2-1)\,I+(A_1-A_2) . \tag{14.3}
```

Bu kombinasyonda yalnız iyonosfer ve bir sabit vardır. GPS L1/L2 için $\mu_2-1=0.647$ olur. Fazlarda $n_1$ ve $n_2$ çevrimlik slip'ler olursa $L_{GF}$ şu kadar atlar:

```math
\Delta L_{GF}=\lambda_1n_1-\lambda_2n_2 . \tag{14.4}
```

Yalnız L1'deki bir çevrim 19.0 cm, yalnız L2'deki bir çevrim 24.4 cm, ikisindeki birer çevrim 5.4 cm eder. $L_{GF}$'nin gürültüsü yalnızca iki fazın gürültüsüdür, yani birkaç milimetre. ([11. bölümdeki](11-antennas.md) faz wind-up'ı $\lambda_j\omega$ yok olmaz; ama uydu ile anten arasındaki bir tam dönüş $L_{GF}$'yi yalnız 5 cm değiştirir ve duran bir istasyonda bu saatler sürer.) İyonosfer yerinde dursaydı iş kolay olurdu.

**İyonosfer değişir.** Yükselen ya da alçalan bir uydu için sinyalin iyonosferdeki yolu kısalır ya da uzar. Gecikme saniyede yaklaşık 0.1 ile 1 mm arasında, bozulmuş koşullarda çok daha fazla değişir. Bu, $L_{GF}$'de 30 s sonra yaklaşık 2 cm'ye, 5 dakika sonra 2 dm'ye kadar çıkar. Ama bu değişim *düzgündür*. Onu bir önceki adımdaki değişimden öngörürüz. $L_{GF}$'nin $t_k$ epokundaki değerine $g_k$ dersek test büyüklüğü şudur:

```math
d_k=(g_k-g_{k-1})-(g_{k-1}-g_{k-2})\,\frac{t_k-t_{k-1}}{t_{k-1}-t_{k-2}} . \tag{14.5}
```

Sabit bir değişim hızı burada yok olur. Eşit aralıklarda bu, ikinci farktır: $g_k-2g_{k-1}+g_{k-2}$.

*Gürültü.* İkinci farkın varyansı $(1+4+1) \sigma_{GF}^2$ olur; iki fazın gürültüsü eşitse $\sigma_{GF}^2=2\sigma_L^2$, dolayısıyla $\sigma_d=\sqrt{12} \sigma_L=3.5 \sigma_L$ bulunur. $\sigma_L=3$ mm için bu 1 cm'dir.

*Eşik.* 4 cm'lik bir değer bu gürültünün dört katıdır ve (1, 1) slip'inin 5.4 cm'sinin hâlâ altındadır. İki iyileştirme yararlıdır. Eşik, aralık uzadıkça biraz büyür, çünkü iyonosferin değişim hızını değiştirecek zamanı artar; örneğin saniyede 0.1 mm eklenir. Eşik ayrıca veriyi izler: uydunun $d_k^2$ değerlerinin yürüyen ortalaması, iyonosferin o anda ne kadar huzursuz olduğunu gösterir:

```math
s_k^2=s_{k-1}^2+0.1\,(d_k^2-s_{k-1}^2),\qquad \text{eşik}=\max(0.04\ \mathrm m+10^{-4}\,\tfrac{\mathrm m}{\mathrm s}\,\Delta t,\ 4\,s_{k-1}) . \tag{14.6}
```

Sintilasyon sırasında, yani sinyal iyonosferdeki küçük düzensizliklerde titreşirken, eşik yükselir ve test veriyi işe yaramaz parçalara bölmez.

*İlk adım.* Bir arkın başlangıcından hemen sonra önceki bir değişim yoktur. Yapılabilecek tek şey, $g_k-g_{k-1}$ farkının kendisini daha geniş bir eşikle karşılaştırmaktır. Seyrek veride ve etkin bir iyonosferde bu adım naziktir: beş dakikada olağan bir değişim bile, bir slip'i hâlâ gösterebilecek her eşiği aşabilir.

**Seyrek veri: ileriye bakmak.** Birkaç dakikada bir epok varsa iyonosferin değişim hızı bir adımdan ötekine eşikten daha çok değişir ve test bunu slip sanır. O zaman yeni bir ark başlatır, bir sonraki epok yine bir "ilk adım" olur ve değişim hızı büyükse bu, uydu tamamen kaybedilene kadar yinelenir. Bunun bir çıkış yolu vardır, çünkü bir slip ile değişim hızındaki bir değişiklik *sonrasında* farklı görünür. Slip bir kez olur: $g_k-g_{k-1}$ adımı onu içerir, bir sonraki adım içermez. Yeni bir değişim hızı ise sürer. Bu yüzden bir sonraki adımla da karşılaştırırız:

```math
e_k=(g_k-g_{k-1})-(g_{k+1}-g_k)\,\frac{t_k-t_{k-1}}{t_{k+1}-t_k} , \tag{14.7}
```

Atlamaya ancak $\lvert d_k\rvert$ *ve* $\lvert e_k\rvert$ birlikte eşiği aşarsa slip deriz. $d_k$'nın bulunmadığı ilk adımda onun yerini, $g_k-g_{k-1}$ için konan geniş sınır alır. Örnek: $L_{GF}$'nin beşer dakikalık değişimleri 0.05, 0.05, 0.25, 0.26, 0.26 m olsun. Üçüncü adımda $d=0.20$ m, ama $e=-0.01$ m bulunur: değişim hızı değişmiştir. Değişimler 0.05, 0.05, 0.25, 0.05, 0.05 m olsaydı ikisi de 0.20 m olurdu: bu bir slip'tir. Bu testteki her şey geçmişle ve *bir* sonraki epokla ilgilidir; bu yüzden gerçek zamanda kullanılamaz.

Bunun bir bedeli vardır. Bir slip artık, değişim hızının aynı anda değişmesinin arkasına saklanabilir ve bir çevrimlik slip'ler daha sık kaçar. Onları konum filtresindeki residual testi (14.8 kısmı) bulmak zorundadır. Buna değer mi? Sekiz istasyonda, ikisinde Güneş'in etkin olduğu üç günde ölçülen değerler:

| aralık | kaybedilen ölçüler, basit test | ileriye bakarak | L1'de bulunan bir çevrimlik slip'ler, basit test | ileriye bakarak |
|---:|---:|---:|---:|---:|
| 30 s | %0.0 | kullanılmaz | %88 | kullanılmaz |
| 120 s | %4.8 | %0.7 | %84 | %73 |
| 300 s | %17.0 | %3.4 | %80 | %52 |

Kararı konumlar verir. Başka dört günde altı istasyon, hareket ediyorlarmış gibi ve iki dakikada bir epokla işlendiğinde basit testle 12, 21 ve 43 mm (doğu, kuzey, yukarı), ileriye bakarak 8, 8 ve 25 mm verdi; üstelik ikincisinde daha çok slip kaçmıştı. Elde tutulan bir uydu, ötekilerin slip'lerini bulmaya yardım eder.

**Belirleyici olan aralıktır.** Saniyede bir ölçüyle iyonosfer sorun değildir ve bir çevrimlik slip'ler açıkça göze çarpar. 30 s'de basit test iyi çalışır; ileriye bakmak yalnızca küçük slip'leri gizlerdi. Birkaç dakikalık aralıkta küçük slip'leri hiçbir test bulamaz. Verinin seyreltilmesi gerekiyorsa slip'leri *önce* arayın. Bunun ne kadar yardım ettiği, altı istasyonun dört günlük 30 saniyelik verisinde, kesintisiz her arkın rastgele bir epokuna büyüklüğü bilinen bir slip konarak ölçüldü (her türden 10 736 slip; çalışma: `cycle_slips`):

| L1 ve L2'deki (L5'teki) çevrimler | bütün epoklar aranınca bulunan (30 s) | 120 s'ye seyreltildikten sonra | 300 s'ye |
|---|---:|---:|---:|
| 1, 0 | %94 | %78 | %51 |
| 0, 1 | %96 | %83 | %61 |
| 1, 1 | %78 | %26 | %7 |
| 2, 2 | %89 | %66 | %29 |
| 5, 4 | %36 | %20 | %7 |
| 9, 7 | %87 | %79 | %74 |
| 4, 3 | %2 | %2 | %7 |

Son satır, 14.5 kısmında anlatılan kör noktadır: 4 ve 3 çevrimde geometry-free kombinasyon 28.5 mm (GPS) ya da 3 mm (Galileo), wide-lane ise bir çevrim değişir. Orada hiçbir aralık yardım etmez. Kalan iki epok arasında bulunan bir slip, sonraki epoka not edilir. Bunun konumlar için önemi, aksi hâlde slip'lerin gözden kaçacağı durumlarda görülür: hareket ediyorlarmış gibi, beş dakikada bir epokla işlenen aynı istasyonlar, slip'ler seyreltilmiş veride arandığında 29, 100 ve 110 mm (doğu, kuzey, yukarı), önceden arandığında 10, 10 ve 26 mm verdi. İki dakikada bir epokla ise fark yoktu.

## 14.4 Melbourne-Wübbena kombinasyonu

İkinci kombinasyon [Melbourne (1985)][melbourne-1985] ve [Wübbena (1985)][wubbena-1985] çalışmalarına dayanır ve 8. bölümde türetilmiştir, (8.26). Onu wide-lane çevrimi cinsinden kullanıyoruz:

```math
b_{MW}=\frac{1}{\lambda_{WL}}\left(\frac{f_1L_1-f_2L_2}{f_1-f_2}-\frac{f_1P_1+f_2P_2}{f_1+f_2}\right),\qquad \lambda_{WL}=\frac{c}{f_1-f_2} . \tag{14.8}
```

Uzaklık, saatler, troposfer *ve iyonosfer* yok olur. Geriye, GPS L1/L2 için $\lambda_{WL}=86.2$ cm'lik çevrimler cinsinden wide-lane ambiguity $N_1-N_2$ ile sabit bias'lar kalır. Bir slip onu şu kadar değiştirir:

```math
\Delta b_{MW}=n_1-n_2 . \tag{14.9}
```

Bedeli, kodun gürültüsüdür. Kod gürültüsü iki frekansta da $\sigma_P$ ise şu bulunur:

```math
\sigma_{MW}\approx\frac{\sqrt{f_1^2+f_2^2}}{f_1+f_2}\cdot\frac{\sigma_P}{\lambda_{WL}}=0.83\,\sigma_P\ [\text{çevrim, }\sigma_P\text{ metre}] . \tag{14.10}
```

$\sigma_P=0.3$ m olan bir kod 0.25 çevrim verir; alçak uydularda, 1 m ile, bu 0.8 çevrim olur. Bu yüzden tek bir değer, arkın o ana kadarki *ortalamasıyla* karşılaştırılır. Kombinasyon bir ark içinde sabit olduğundan öngörülecek bir trend yoktur. Ortalama ve varyans, veriyi saklamadan adım adım güncellenir ((5.1) ile karşılaştırın):

```math
\bar b_n=\bar b_{n-1}+\frac{b_n-\bar b_{n-1}}{n},\qquad s_n^2=s_{n-1}^2+\frac{(b_n-\bar b_{n-1})^2-s_{n-1}^2}{n} . \tag{14.11}
```

Yeni bir değer $\lvert b_n-\bar b_{n-1}\rvert\le\max(4 s_{n-1},\ 1.8)$ ise arka aittir. Alt sınır, kodu çok sakin olan arkların koddaki yavaş bir hata yüzünden bölünmesini önler. Wide-lane'i yürüyen bir ortalamayla izleme ve her yeni değeri kendi saçılımına göre sınama düşüncesi [Blewitt (1990)][blewitt-1990] çalışmasından gelir.

İki kombinasyon birbirini tamamlar. Geometry-free kombinasyon tek çevrimleri görür ama iyonosferden etkilenir. Melbourne-Wübbena iyonosfere ve aralığa aldırmaz, ama frekanslar arasında yalnız iki ve daha fazla çevrimlik farkları görür.

## 14.5 Kimsenin görmediği slip'ler

Bir slip, $\lambda_1n_1\approx\lambda_2n_2$ olduğunda geometry-free kombinasyonda görünmez; yani şu durumda:

```math
\frac{n_1}{n_2}\approx\frac{\lambda_2}{\lambda_1}=\frac{f_1}{f_2}=\frac{154}{120}=\frac{77}{60}=1.2833 . \tag{14.12}
```

Birbirini tam olarak götüren yalnız L1'deki 77 ile L2'deki 60 çevrimdir. Ama küçük sayılarla iyi yaklaşımlar vardır: $4/3$, $5/4$ ve $9/7$. Melbourne-Wübbena kombinasyonunda ise bir slip, $n_1-n_2$ küçük olduğunda görünmez. İkisinden de kaçan çiftleri arayalım.

```python
import numpy as np

C = 299_792_458.0
systems = {"GPS L1/L2": (1575.42e6, 1227.60e6), "Galileo E1/E5a": (1575.42e6, 1176.45e6), "BeiDou B1I/B3I": (1561.098e6, 1268.52e6)}


def jumps(n1, n2, f1, f2):
    """Jump of geometry-free [m], Melbourne-Wuebbena [cycles] and ionosphere-free phase [m]."""
    return C / f1 * n1 - C / f2 * n2, n1 - n2, C * (f1 * n1 - f2 * n2) / (f1**2 - f2**2)


print("GPS L1/L2     (n1, n2)   geometry-free   Melbourne-W.   ionosphere-free")
for pair in ((1, 0), (0, 1), (1, 1), (4, 3), (5, 4), (9, 7), (77, 60)):
    gf, mw, iof = jumps(*pair, *systems["GPS L1/L2"])
    print(f"              {str(pair):9s} {1e3 * gf:10.1f} mm {mw:8d} cycles {iof:12.3f} m")
print("below 43 mm and below 1.8 cycles, all pairs up to 100 cycles:")
for name, f in systems.items():
    hidden = [(a, b) for a in range(1, 101) for b in range(-100, 101)
              if abs(jumps(a, b, *f)[0]) < 0.043 and abs(jumps(a, b, *f)[1]) < 1.8]
    print(f"   {name:15s}", ", ".join(f"{p}: {1e3 * jumps(*p, *f)[0]:.0f} mm, ionosphere-free {jumps(*p, *f)[2]:.2f} m" for p in hidden))
```

```text
GPS L1/L2     (n1, n2)   geometry-free   Melbourne-W.   ionosphere-free
              (1, 0)         190.3 mm        1 cycles        0.484 m
              (0, 1)        -244.2 mm       -1 cycles       -0.377 m
              (1, 1)         -53.9 mm        0 cycles        0.107 m
              (4, 3)          28.5 mm        1 cycles        0.805 m
              (5, 4)         -25.4 mm        1 cycles        0.912 m
              (9, 7)           3.2 mm        2 cycles        1.718 m
              (77, 60)         0.0 mm       17 cycles       14.653 m
below 43 mm and below 1.8 cycles, all pairs up to 100 cycles:
   GPS L1/L2       (4, 3): 29 mm, ionosphere-free 0.81 m, (5, 4): -25 mm, ionosphere-free 0.91 m
   Galileo E1/E5a  (4, 3): -3 mm, ionosphere-free 0.76 m
   BeiDou B1I/B3I  (5, 4): 15 mm, ionosphere-free 0.99 m, (6, 5): -29 mm, ionosphere-free 1.10 m
```

![İki frekanstaki slip çiftleri ve onları gösteren kombinasyon](figures/ch14-pairs.svg)

*Şekil 14.1. Her nokta, GPS'in L1 ve L2 frekanslarındaki bir slip çiftidir. Mavi: geometry-free kombinasyon gösterir (43 mm'den fazla). Yeşil: yalnız Melbourne-Wübbena gösterir (iki çevrim veya daha fazla). Kırmızı: hiçbiri göstermez. Çizgi, geometry-free kombinasyonun kör olduğu (14.12) doğrultusudur.*

GPS L1/L2'de bütün çiftler içinde yalnız ikisi (ve bunların ters işaretlileri) iki testten de gizlenir: (4, 3) ve (5, 4). Geometry-free kombinasyonda yalnız 3 mm eden (9, 7) çifti wide-lane'i iki çevrim değiştirir. Galileo E1/E5a'da (4, 3) çifti 3 mm ile neredeyse tamamen görünmezdir. Bunun önemi var mı? Yanıtı son sütun verir: konumun hesaplandığı ionosphere-free faz
0.8 m atlar. Böyle bir hata konumun içinde saklanamaz. Filtrenin residual'larında ortaya çıkar ve orada bulunur (14.8 kısmı). Üçüncü bir frekans da yardım eder, çünkü bir frekans çiftinden kaçan slip'i başka bir çift görür.

**Testler iş başında.** Bir uyduyu bir saat boyunca, üç slip'le simüle ediyoruz.

```python
f1, f2 = systems["GPS L1/L2"]
lam1, lam2, mu2 = C / f1, C / f2, (f1 / f2)**2
t = np.arange(120) * 30.0
rng = np.random.default_rng(14)
rho = 2.2e7 - 450.0 * t + 0.045 * t**2                          # distance and clocks [m]
iono = 4.0 + 1.2 * np.sin(t / 1500.0)                           # ionospheric delay on L1 [m]
L = np.column_stack([rho - iono, rho - mu2 * iono]) + 0.002 * rng.normal(size=(120, 2))
P = np.column_stack([rho + iono, rho + mu2 * iono]) + 0.2 * rng.normal(size=(120, 2))
for epoch, n1, n2 in ((40, 1, 0), (70, 9, 7), (100, 4, 3)):
    L[epoch:] += (lam1 * n1, lam2 * n2)

gf = L[:, 0] - L[:, 1]
wide = (f1 * L[:, 0] - f2 * L[:, 1]) / (f1 - f2) - (f1 * P[:, 0] + f2 * P[:, 1]) / (f1 + f2)
mw = wide / (C / (f1 - f2))
second = np.zeros(120)
second[2:] = gf[2:] - 2 * gf[1:-1] + gf[:-2]                    # equation (14.5)
print("epoch   change of L1 [m]   geometry-free, (14.5) [mm]   change of MW [cycles]")
for k in (39, 40, 70, 100, 101):
    print(f"{k:5d}   {L[k, 0] - L[k - 1, 0]:16.3f}   {1e3 * second[k]:26.1f}   {mw[k] - mw[k - 1]:21.2f}")

from pygnsslab.preprocess.cycle_slip import detect_cycle_slips

epochs = np.datetime64("2024-04-09T00:00", "ns") + (t * 1e9).astype("timedelta64[ns]")
slip, usable = detect_cycle_slips(epochs, P[:, None, :], L[:, None, :], np.zeros((120, 1, 2), int), np.array([[f1, f2]]))
print("arcs start at the epochs", np.where(slip[:, 0])[0])
```

```text
epoch   change of L1 [m]   geometry-free, (14.5) [mm]   change of MW [cycles]
   39         -10381.517                         -7.3                   -0.01
   40         -10300.326                        187.7                    1.38
   70          -7868.788                          8.1                    1.90
  100          -5439.732                         23.4                    0.96
  101          -5359.489                        -15.8                    0.09
arcs start at the epochs [ 0 40 70]
```

Fazın kendisi adım başına 5 ile 10 kilometre arası değişiyor; bunun içinde 19 cm'yi kimse bulamaz. Birinci slip geometry-free kombinasyonda göze çarpıyor, ikincisi yalnız Melbourne-Wübbena'da. Üçüncüsü, (4, 3), beklendiği gibi bulunamıyor.

![Üç slip'i olan simüle edilmiş bir uydunun fazı, geometry-free ve Melbourne-Wübbena kombinasyonu](figures/ch14-combinations.svg)

*Şekil 14.2. Örnekteki simüle uydu; slip'ler (1, 0), (9, 7) ve (4, 3) çevrim. Üstte: fazın kendisinde hiçbir şey görülmez. Ortada: test büyüklüğü (14.5) ve sınırı. Altta: Melbourne-Wübbena kombinasyonu; kesikli çizgiler gerçek değerlerdir.*

Şekilde göz, üçüncü slip'i alt panelde bulur: ondan sonraki noktalar ortalama bir çevrim daha yukarıdadır. Olası bir slip'ten *sonraki* birkaç epokun ortalamasına bakan bir test de onu bulabilir (14.12 kısmı bunu yapar). Tek tek yeni değerlerin testi bulamaz, çünkü bir çevrim gürültünün yalnızca birkaç katıdır.

**Kuralların geri kalanı.** Verideki birkaç dakikadan uzun bir boşluk, testler geçilse bile yeni bir ark başlatır, çünkü o zaman (14.5) öngörüsünün bir değeri kalmaz. Yalnız bir ya da iki epokluk arklar kullanılmaz: ambiguity'lerinin bedeli, sağladıkları katkı kadardır.

## 14.6 Tek frekans: uyduları karşılaştırmak

Tek frekansta geometry-free kombinasyon yoktur. Kod eksi faz, $P-L=2I-A+\text{gürültü}$, geometriden arınmıştır ama yalnız metrelerce büyüklükteki atlamaları gösterir. Tek çevrimler için iki epok arasında bütün uyduları karşılaştırırız.

$z^s$, ölçülen fazdan hesaplanabilen her şeyin çıkarılmış hâli olsun: yaklaşık konumdan hesaplanan uzaklık, uydu saati, troposfer, wind-up ve bir haritadan alınan iyonosfer gecikmesi. Bunun bir epoktan ötekine *değişimi* neleri içerir?

```math
y^s=\Delta z^s=c\,\Delta dt_r-(\mathbf u^s)^\top\mathbf d-\Delta I_{\text{rest}}^s+\Delta\varepsilon^s+\lambda\,n^s . \tag{14.13}
```

* Ambiguity, sabit olduğu sürece yok olur.
* Alıcı saatinin değişimi $c \Delta dt_r$ bütün uydularda aynıdır.
* $\mathbf d$, alıcının iki epok arasındaki yer değiştirmesidir. Etkisi, (4.29)'daki gibi bakış doğrultusuna izdüşümüdür. Duran bir alıcıda $\mathbf d=\mathbf 0$ olur. Yaklaşık konumdaki bir hata, iki epokta da aynı olduğu sürece neredeyse hiç rol oynamaz: yalnız $\mathbf u^s$ vektörünün yavaş dönmesiyle girer. 1 m'lik bir hatadan 30 s'de birkaç milimetre kalır.
* İyonosfer gecikmesinin haritayla açıklanamayan değişimi ve gürültü küçüktür: milimetrelerden birkaç santimetreye kadar.
* $n^s$ slip'tir; aradığımız odur. Neredeyse bütün uydularda sıfırdır.

**Dengeleme.** $n$ uydu için bu, doğrusal bir modeldir: $\mathbf y=\mathbf A\mathbf x+\mathbf e$. Hareketli alıcıda satırlar $(\mathbf u^{s\top},\ 1)$ biçimindedir ve dört bilinmeyen vardır; duran alıcıda yalnız birlerden oluşan bir sütun bulunur. $\mathbf d$'nin işareti önemli değildir, çünkü değeri bizi ilgilendirmez. Eşit ağırlıklarla residual'lar şöyledir:

```math
\mathbf r=\mathbf M\mathbf y,\qquad \mathbf M=\mathbf I-\mathbf A(\mathbf A^\top\mathbf A)^{-1}\mathbf A^\top . \tag{14.14}
```

$\mathbf M$ simetriktir ve $\mathbf M\mathbf M=\mathbf M$ sağlanır (4.6 kısmı). Köşegen elemanları redundancy sayılarıdır. $\mathbf M\mathbf A=\mathbf 0$ olduğu için saat ve yer değiştirme, değerleri ne olursa olsun $\mathbf r$'den silinmiştir.

**Bir tuzak: hesaplanan kısım arada öğrenmemelidir.** $z^s$'nin hesaplanan kısmı için bir konum gerekir ve program bunu filtresinden alır. Ama filtre öğrendikçe konumunu değiştirir. Statik bir çözümün başında ilk güncellemeler, alıcı yerinde durduğu hâlde kestirimi metrelerce kaydırır. $z^s(t_{k-1})$ eski konumla, $z^s(t_k)$ yeni konumla hesaplanmışsa farkları bu
$\boldsymbol\delta$ düzeltmesini içerir; bu da her uyduda farklıdır. Sanki bütün uydularda slip olmuş gibi görünür. Bütün ambiguity'ler yeniden kurulur ve filtre her epokta baştan başlar. Çaresi, iki epoku da *aynı* konuma indirgemektir. $\rho$, $-\mathbf u^\top\boldsymbol\delta$ kadar değiştiği için ölçülen eksi hesaplanan $+\mathbf u^\top\boldsymbol\delta$ kadar değişir ve saklanan değer şöyle düzeltilir:

```math
z^s(t_{k-1})\ \leftarrow\ z^s(t_{k-1})+\mathbf u^s(t_{k-1})^\top(\mathbf x_k-\mathbf x_{k-1}), \tag{14.15}
```

Burada $\mathbf x_{k-1}$ ve $\mathbf x_k$, kullanılmış olan konumlardır. Aynı nedenle kestirilen troposfer düzeltmeleri $z^s$'nin dışında bırakılır; yalnız model girer. Veriyi sınayan bir test veriye ve sabit modellere dayanmalıdır, hâlâ değişmekte olan durumlara değil.

**Hangi uydularda slip oldu?** Slip'lerin bir $S$ uydu grubunda olduğunu varsayalım. Bu uyduların her birine, yalnız kendi ölçüsünde geçen ek bir bilinmeyen $s_i=\lambda n^i$ veriyoruz. Residual'larda slip'ler $\mathbf M_{:,S} \mathbf s$ olarak görünür; burada $\mathbf M_{:,S}$, $\mathbf M$'nin $S$'ye ait sütunlarıdır. En iyi $\mathbf s$, kalan residual'ları olabildiğince küçülten değerdir:

```math
\lVert\mathbf r-\mathbf M_{:,S}\,\mathbf s\rVert^2\rightarrow\min\quad\Rightarrow\quad \mathbf M_{:,S}^\top\mathbf M_{:,S}\,\hat{\mathbf s}=\mathbf M_{:,S}^\top\mathbf r .
```

$\mathbf M_{:,S}^\top\mathbf M_{:,S}$, $\mathbf M\mathbf M=\mathbf M$ matrisinin $S$'nin satır ve sütunlarından oluşan parçasıdır; ona $\mathbf M_{SS}$ diyoruz. $\mathbf M_{:,S}^\top\mathbf r$ de $\mathbf M\mathbf r=\mathbf r$ vektörünün $S$'ye ait parçasıdır. Buna göre:

```math
\hat{\mathbf s}=\mathbf M_{SS}^{-1}\,\mathbf r_S,\qquad \mathbf r'=\mathbf r-\mathbf M_{:,S}\,\mathbf M_{SS}^{-1}\,\mathbf r_S . \tag{14.16}
```

$\hat{\mathbf s}$ slip'lerin büyüklüğü, $\mathbf r'$ de ötekilerin residual'larıdır. Tek bir uydu için $\hat s_i=r_i/M_{ii}$ olur: residual, slip'in yalnız $M_{ii}$ kadarını gösterir, bölme işlemi bütününü geri verir. Grubun kendisi için $\mathbf r'_S=\mathbf r_S-\mathbf M_{SS}\mathbf M_{SS}^{-1}\mathbf r_S=\mathbf 0$ bulunur. Kendine ait bir bilinmeyeni olan ölçü modele tam uyar ve öteki bilinmeyenlere hiçbir katkı vermez. Demek ki $\mathbf r'$, grup dengelemenin *dışında bırakılmış* olsaydı ne bulunacaksa odur. Bu,
genel ve yararlı bir gerçektir; bir slip'in yeni bir ambiguity ile giderilebilmesinin nedeni de budur.

Tek bir matrisle yazarsak $\mathbf r'=\mathbf M'\mathbf y$ olur ve buradaki matris şudur:

```math
\mathbf M'=\mathbf M-\mathbf M_{:,S}\,\mathbf M_{SS}^{-1}\,\mathbf M_{S,:} . \tag{14.17}
```

$\mathbf M\mathbf M=\mathbf M$ kullanılarak çarpımlar açılırsa $\mathbf M'\mathbf M'=\mathbf M'$ bulunur. Demek ki $\mathbf M'$ de bir izdüşüm matrisidir ve tek bir ölçünün varyansı birim alındığında $\mathbf r'$'nün kovaryans matrisidir. 4.14 kısmındaki gibi, kalan bir uydunun residual'ı eşiğiyle karşılaştırılmadan önce $\sqrt{M'_{ii}}$'ye bölünür ([Baarda, 1968][baarda-1968]). $r'_i/\sqrt{M'_{ii}}$ değerine o uydunun *uyumsuzluğu* (misfit) diyoruz. Bu formüllerle her grup, yeni bir dengeleme yapmadan denenebilir: yalnız küçük bir matrisin tersi alınır.

## 14.7 Outlier testleri üzerine bir ders

Doğru grup hangisidir? İlk akla gelen, 4.14 kısmındaki yoldur: uyumsuzluğu en büyük uyduyu çıkar, yeniden dengele ve kalanların hepsi uyuşana kadar böyle sürdür ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 24. bölüm). Ölçüsü bol olan ağlarda bu iyi çalışır. Burada ise fena hâlde yanılabilir; örnek bunun iki ayrı nedenini gösterir.

Dokuz uydu ölçülüyor, alıcı hareketli. 5 numaralı uyduda 100 çevrimlik (19 m) bir slip var. Bu uydunun verisi daha önce huzursuz olduğu için uyarlanan eşiği 0.8 m'dir, ötekilerinki 8.5 cm.

```python
lam = C / 1575.42e6
azimuth = np.radians([15, 60, 95, 140, 180, 215, 260, 300, 340])
elevation = np.radians([55, 20, 70, 35, 25, 60, 15, 45, 30])
u = np.column_stack([np.cos(elevation) * np.sin(azimuth), np.cos(elevation) * np.cos(azimuth), np.sin(elevation)])
threshold = np.full(9, 0.085)
threshold[4] = 0.8
rng = np.random.default_rng(3)
y = 0.4 + 0.005 * rng.normal(size=9)                    # clock change 0.4 m, noise 5 mm
y[4] += 100 * lam                                       # satellite 5 slips


def misfits(y, u, left_out=()):
    """Misfit of every satellite if a group is left out; for the group the size of the slips."""
    a = np.column_stack([u, np.ones(len(u))])
    m = np.eye(len(u)) - a @ np.linalg.solve(a.T @ a, a.T)
    r, g = m @ y, list(left_out)
    if not g:
        return r / np.sqrt(np.diag(m))
    size = np.linalg.solve(m[np.ix_(g, g)], r[g])                                       # (14.16)
    red = np.diag(m) - np.sum(m[:, g].T * np.linalg.solve(m[np.ix_(g, g)], m[g]), axis=0)  # (14.17)
    out = (r - m[:, g] @ size) / np.sqrt(np.maximum(red, 1e-9))
    out[g] = size
    return out


def one_by_one(y, u, threshold):
    out = []
    while len(y) - len(out) >= 6:
        w = np.abs(misfits(y, u, out)) / threshold
        w[out] = 0
        if w.max() <= 1:
            break
        out.append(int(w.argmax()))
    return out


out = one_by_one(y, u, threshold)
left = [i for i in range(9) if i not in out]
a = np.column_stack([u, np.ones(9)])
x = np.linalg.lstsq(a[left], y[left], rcond=None)[0]
print("largest misfits / threshold at the start:", (np.abs(misfits(y, u)) / threshold).round(0))
print("taken out one by one: satellites", [i + 1 for i in out], " left:", [i + 1 for i in left])
print("largest residual of those left [m]      :", np.abs(y[left] - a[left] @ x).max().round(3))
print("apparent displacement of the receiver   :", np.linalg.norm(x[:3]).round(0), "m")
w = misfits(y, u, [4])
print("only satellite 5 left out: misfits [mm] :", (1e3 * np.delete(w, 4)).round(1), " slip", (w[4] / lam).round(2), "cycles")
```

```text
largest misfits / threshold at the start: [37. 30.  5. 97. 17. 43. 98. 14. 36.]
taken out one by one: satellites [7, 4, 2, 9]  left: [1, 3, 5, 6, 8]
largest residual of those left [m]      : 0.104
apparent displacement of the receiver   : 34.0 m
only satellite 5 left out: misfits [mm] : [ 8.6 -6.6 -3.1  5.4 -4.4  3.1 -2.1 -1. ]  slip 100.04 cycles
```

Yöntem dört iyi uyduyu çıkarmış, kötüsünü tutmuştur. Geriye kalan beş uydu, 34 m uzaktaki bir konumda, sınırları içinde birbiriyle uyuşur.

![Dokuz uydunun uyumsuzlukları ve iki yöntemin bunlardan çıkardığı sonuç](figures/ch14-masking.svg)

*Şekil 14.3. Örnek (simülasyon). Solda: bütün uyduların, sınırları birim alınarak uyumsuzlukları; slip 5 numaralı uyduda (turuncu), ama ötekiler daha kötü görünüyor. Ortada: en kötüyü tekrar tekrar çıkarmanın sonucu. Dört iyi uydu dışarıda bırakılmış ve onlarda 21 m'ye varan slip'ler olmuş gibi görünüyor. Sağda: her şeyi açıklayan en küçük grup yalnızca 5 numaralı uydudur.*

**Birinci neden: kötü uydu, en şüpheli görünen uydu değildir.** Slip çözümü kendine çeker ve bunun sonucunda *bütün* uyduların residual'ları büyür. Buna *swamping* (iyi ölçülerin de kötü görünmesi) denir. Buna yol açan uydunun uyumsuzluğu da büyüktür, ama geniş eşiğine oranla ötekilerden iyi görünür. Kendini *maskeler* (masking).

**İkinci neden: az sayıda ölçü her zaman uyuşur.** Dört bilinmeyen için beş uydu kaldığında redundancy birdir. Bunların "uyuşup uyuşmadığına" tek bir sayı karar verir. Seçilebilecek yeterince farklı beşli grup varsa bunlardan biri rastlantıyla uyuşur. Redundancy sıfırsa her grup uyuşur. Kalan ölçülerin uyuşması, ancak ölçü sayısı bilinmeyen sayısından açıkça fazlaysa kanıt sayılır.

Daha iyi bir aramanın kuralları bu hatadan çıkar:

1. *En küçük açıklamayı arayın.* Önce her uyduyu, slip olan tek uydu oymuş gibi deneyin, sonra her çifti; daha büyük gruplara ancak ondan sonra geçin (bunlar en iyi küçük gruptan adım adım kurulur, çünkü hepsini denemek için sayıları çok fazladır). Çelişkileri tek bir uydu açıklıyorsa dördünü suçlamak için neden yoktur. Aynı büyüklükteki gruplardan $(\text{uyumsuzluk}/\text{eşik})^2$ toplamı en küçük olan seçilir.
2. *Enkaza bakarak karar vermeyin.* Her grup, dışarıda bırakıldıktan sonra *ötekilerin* uyuşmasına göre değerlendirilir; hatanın çoktan bozduğu bir çözümün residual'larına göre değil.
3. *Gerçek kanıt isteyin.* Bilinmeyen sayısından en az iki fazla uydu ve bütün uyduların en az yarısı uyuşmalıdır.
4. *Yenilgiyi kabul edin.* Hiçbir grup bunu sağlamıyorsa bütün fazları kesilmiş sayın. Bütün ambiguity'ler yeniden kurulur. Bu bir süre doğruluğa mal olur ama dürüst olandır.
5. *Bildiğinizi kullanın.* Duran bir alıcıda yer değiştirme sıfırdır. Dört yerine bir bilinmeyenle her uyduyu bütün ötekiler denetler ve yanlış bir uyuşma neredeyse olanaksızdır.

Grupların sayısı hepsini denemeye yetecek kadar küçüktür: 12 uyduda 12 tekli grup ve 66 çift vardır, her birinde 1 ya da 2 boyutlu bir matrisin tersi alınır. Aşağıdaki deney iki yolu karşılaştırır. Her durumda iki uyduda 5 ile 150 çevrim arası slip vardır; bütün eşikler eşittir, böylece birinci neden rol oynamaz.

```python
from pygnsslab.preprocess.cycle_slip import time_difference_slips

print("satellites   one by one: right, wrong   smallest group: right, wrong, all set up anew")
for n in (7, 8, 10, 12):
    single, group = [0, 0], [0, 0, 0]
    for seed in range(300):
        rng = np.random.default_rng(seed)
        az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(12, 80, n))
        v = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
        bad = set(rng.choice(n, 2, replace=False).tolist())
        z = 0.4 + 0.005 * rng.normal(size=n)
        z[list(bad)] += lam * rng.integers(5, 151, 2) * rng.choice([-1, 1], 2)
        limit = np.full(n, 0.085)
        single[set(one_by_one(z, v, limit)) != bad] += 1
        found = set(np.where(time_difference_slips(z, v, limit)[0])[0].tolist())
        group[0 if found == bad else 2 if len(found) == n else 1] += 1
    print(f"{n:10d}   {single[0]:17d} {single[1]:6d}   {group[0]:21d} {group[1]:6d} {group[2]:18d}")
```

```text
satellites   one by one: right, wrong   smallest group: right, wrong, all set up anew
         7                 224     76                       0      0                300
         8                 250     50                     300      0                  0
        10                 285     15                     300      0                  0
        12                 296      4                     300      0                  0
```

Alıcı hareketliyken yedi uyduda iki slip güvenilir biçimde bulunamaz: geriye beş uydu kalırdı. Daha iyi olan yöntem bunu bildirir ve yeniden başlar. Bu simülasyonda, büyük slip'lerle, sekiz uydudan başlayarak ikisini de bulur. Slip'ler yalnız bir ile üç çevrim arasındaysa yanlış bir çift veriyi bazen doğrusu kadar iyi açıklayabilir (alıştırma 14.8). Hiçbir kural, veride bulunmayan bilgiyi çıkaramaz.

Bu yalnız kuramsal bir durum değildir. Patch antenli düşük maliyetli alıcıların verisinde basit yöntem, pygnsslab ile ölçüldüğüne göre kinematik çözümleri 165 m'ye kadar kaydırdı (çalışma: `single_frequency`). Daha önce hiçbir jeodezik alıcıda bu sorun görülmemişti. Aynı sınırlar her outlier aramasında, sonraki kısımdaki filtrede de [22. bölümdeki](22-network-adjustment.md) ağlarda da vardır.

14.6 kısmındaki tuzak aynı fonksiyonla gösterilebilir. Alıcı duruyor ve hiçbir uyduda slip yok, ama filtre iki epok arasında konumunu yaklaşık 2 m düzeltmiş:

```python
rng = np.random.default_rng(8)
z = 0.4 + 0.005 * rng.normal(size=9)
delta = np.array([0.8, -1.1, 1.9])                      # correction of the position by the filter [m]
limit = np.full(9, 0.085)
for name, values in (("same position at both epochs", z), ("each epoch with its own position", z + u @ delta)):
    print(f"{name:33s}: {time_difference_slips(values, u, limit, moving=False)[0].sum()} of 9 satellites declared as slipped")
```

```text
same position at both epochs     : 0 of 9 satellites declared as slipped
each epoch with its own position : 9 of 9 satellites declared as slipped
```

**Testin göremediği.** 7 ile 8.5 cm arasındaki eşiklerle, bir çevrimlik (19 cm) bir slip, uydu iyi denetleniyorsa görülür. Bazı alıcıların izleme başladıktan sonra bir süre ürettiği yarım çevrimler ([Romero, 2020][romero-2020]) sınırdadır. İyonosfer iki epok arasında farklı uydularda birkaç santimetreden fazla farklı değişiyorsa eşik, (14.6)'daki gibi buna uymak zorundadır ve tek çevrimler gözden kaçar.

## 14.8 Filtrede outlier'lar

Veri hazırlandıktan sonra filtre her ölçüyü bir kez daha sınar. Residual'ları son savunma hattıdır: kaçan slip'lere (örneğin (4, 3)), yansımalardan doğan kod hatalarına ya da kötü uydu saatlerine karşı.

**Güncellemeden önce mi, sonra mı?** 5.7 kısmı, innovation testinin doğru bir öngörü istediğini göstermişti; saat ve konum her epokta yeniyse böyle bir öngörü yoktur. Bu yüzden güncellemeden *sonraki* residual'lar sınanır. Biri çok büyükse durum öngörüye geri alınır, ölçüye aşağıda anlatıldığı gibi davranılır ve güncelleme yinelenir. Her geçişte yalnız en kötü ölçü ele alınır, çünkü o
ötekilerin residual'larını da bozar.

**Sınırlar.** Bir residual, standart sapmasının $k$ katını *ve* mutlak bir alt sınırı aşarsa şüphelidir, (4.44). GPS L1/L2'nin ionosphere-free kombinasyonu (çarpan 2.98), $\sigma_P=0.3$ m, $\sigma_L=3$ mm, $\sqrt{1+1/\sin^2E}$ yükseklik açısı modeli ve $k=4$ için sayılar:

| yükseklik açısı | fazın $\sigma$ değeri | sınır, alt sınır 3 cm | kodun $\sigma$ değeri | sınır, alt sınır 3 m |
|---|---|---|---|---|
| 90° | 13 mm | 5 cm | 1.3 m | 5.1 m |
| 30° | 20 mm | 8 cm | 2.0 m | 8.0 m |
| 10° | 52 mm | 21 cm | 5.2 m | 21 m |

Yalnız L1'deki bir çevrimlik slip ionosphere-free fazı 48 cm, yalnız L2'deki 38 cm, (4, 3) ise 81 cm değiştirir. Bunlar sınırları her yerde aşar. (1, 1) slip'i onu yalnız 10.7 cm değiştirir ve alçak yükseklik açılarında testten geçerdi. O, geometry-free kombinasyonun işidir. Residual'ın slip'ten küçük olduğuna dikkat edin; residual, slip ile ölçünün redundancy sayısının çarpımıdır: uydu azsa slip'in bir kısmı konuma gider.

**Şüpheli bir kod ölçüsü** o epokta dışarıda bırakılır. Bir sonrakine yeni bir şans tanınır.

**Şüpheli bir faz ölçüsü** bulunamamış bir slip gibi ele alınır: ambiguity yeniden kurulur ve ölçü güncellemede kalır. (14.16)'dan sonraki açıklamaya göre yeni bilinmeyen, ölçüyü bütünüyle içine alır. Öteki durumlara etkisi *bu epokta* ölçüyü dışarıda bırakmakla aynıdır. Yararı sonra gelir. Bu bir slip idiyse yeni ambiguity artık doğrudur. Yalnızca ölçüyü dışarıda bırakıp
eski ambiguity'yi tutsaydık bir sonraki epok aynı nedenle reddedilirdi, ondan sonraki de, ve böyle sürerdi. Bedel, yalnızca tek bir kötü ölçü söz konusuysa ödenir: belki bir santimetreye kadar bilinen eski ambiguity kaybolur.

**Yöntemin sınırları.** Epok başına reddedilen ölçü sayısı sınırlanmalıdır. Ölçülerin üçte biri şüpheliyse "biri yanlış, ötekiler doğru" varsayımı artık geçerli değildir. O zaman tipik neden yanlış ölçüler değil, filtre durumunun yanlış olmasıdır. Doğruluk gerçekte olduğundan iyi varsayılırsa da iyi ölçüler atılır; bu çözümü kötüleştirir, ötekilerin residual'larını büyütür. Alt sınırlar buna karşı korur.

## 14.9 Alıcı saati atladığında

Sıradan bir alıcının osilatörü saniyede yaklaşık 0.1 ile 1 mikrosaniye arası sürüklenir. Bir saatlik sürenin sonunda alıcının saati bir milisaniye yanlış olurdu. Bazı alıcılar saati sürekli ayarlar. Bazıları ise onu kendi hâline bırakır ve hata fazla büyüdüğünde tam bir milisaniye düzeltir ([Guo ve Zhang, 2014][guo-zhang-2014]). Işık bir milisaniyede şu kadar yol alır:

```math
c\cdot10^{-3}\ \mathrm s=299\,792.458\ \mathrm m . \tag{14.18}
```

Zaman etiketi, kod ve faz üçü birden yeni saati izlerse atlama zararsızdır: bu, zaten her epokta yeni bir bilinmeyen olan saat hatasındaki bir değişimdir. Sorun, alıcı yalnız kodu düzeltip fazı olduğu gibi sürdürdüğünde (ya da tersini yaptığında) başlar. O zaman kod eksi faz *bütün uydularda* 299 792.458 m'nin aynı katı kadar atlar ve
ambiguity'lerin de aynı değer kadar değişmesi gerekirdi. Bunu sınamayan bir program bütün uydularda aynı anda slip görür ve bütün ambiguity'leri kaybeder.

**Bulunması.** Her uydu için $P-L$'nin iki epok arasındaki değişimi hesaplanır. Bu değişim, iyonosfer gecikmesindeki değişimin iki katını ve gürültüyü içerir; ikisi birlikte en çok birkaç metredir. Bütün uyduların *medyanı*, (14.18)'in en yakın tam katıyla karşılaştırılır. Şu iki koşulda bir atlama kabul edilir:

* medyan, sıfırdan farklı bir tam kata bir tolerans (50 m) içinde yakınsa ve
* uyduların çoğu (%70'i, en az üçü) onunla uyuşuyorsa.

İkinci koşul saati cycle slip'ten ayırır. Slip tek bir uyduyu etkiler. Hepsinde birden 1 575 420 çevrimlik, yani L1'de bir milisaniyelik bir değer rastlantı olamaz.

**Onarım.** O ana kadarki bütün atlamaların toplamı, (14.18) ile çarpılarak fazlara eklenir. Bu değer tam olarak bilinir; bu yüzden onarım hata eklemez ve ambiguity'ler sabit kalır.

```python
n_sat, n_ep = 8, 100
rng = np.random.default_rng(1)
distance = 2.2e7 + 3e6 * rng.random(n_sat) + np.outer(np.arange(n_ep) * 30.0, rng.uniform(-600, 600, n_sat))
code = distance + 0.5 * rng.normal(size=(n_ep, n_sat))
phase = distance + 7.0 * rng.normal(size=n_sat) + 0.003 * rng.normal(size=(n_ep, n_sat))
millisecond = C * 1e-3
code[30:] -= millisecond                                  # the receiver corrects the code only, twice
code[80:] -= millisecond
phase[55:, 2] += 23 * lam                                 # and one ordinary slip

difference = code - phase
correction, total = np.zeros(n_ep), 0
for k in range(1, n_ep):
    step = difference[k] - difference[k - 1]
    n = round(np.median(step) / millisecond)
    if n != 0 and np.mean(np.abs(step - n * millisecond) < 50.0) > 0.7:
        total += n
        print(f"epoch {k}: jump of {n} ms")
    correction[k] = total * millisecond
repaired = phase + correction[:, None]
rest = np.diff(code - repaired, axis=0)
print("largest step of code minus phase afterwards:", np.abs(rest).max().round(1), "m, satellite", np.unravel_index(np.abs(rest).argmax(), rest.shape)[1] + 1)
```

```text
epoch 30: jump of -1 ms
epoch 80: jump of -1 ms
largest step of code minus phase afterwards: 4.8 m, satellite 3
```

3 numaralı uydudaki slip'e bu yöntem dokunmaz; o, önceki kısımlardaki testlere kalır.

*Neden kod değil de faz?* Filtrenin saat durumu her epokta koddan başlar, zaman etiketleri de koda aittir. Koddaki bir atlama, saatin yalnızca başka bir değeridir. Bu yüzden faz kodla uyumlu hâle getirilir.

## 14.10 Bir veri kümesini anlatan sayılar

Veriyi işlemeden önce bazı sayılara bakmaya değer ([Estey ve Meertens, 1999][estey-meertens-1999]).

**Tamlık.** Dosyadaki epok sayısının, zaman aralığından ve ölçü aralığından beklenen sayıya oranı.

**Slip başına ölçü sayısı.** Tam ölçülerin sayısının, bulunan slip'lerin sayısına oranı; arkların kaçınılmaz başlangıçları sayılmaz. İyi bir istasyonda bu yüzlerden binlere kadardır, bir şehir sokağındaki alıcıda birkaç on.

**Sinyal gücü.** Uydu ve sinyal başına ortalama $C/N_0$, 4.13 kısmına bakın. Bütün uydularda düşük bir değer anteni ya da kabloyu, tek bir yönde düşük bir değer ise bir engeli gösterir.

**Kod multipath'i.** Yansımalar kodu fazdan çok daha fazla bozar. Konumu bilmeden kodun hatasını ölçebilir miyiz? Bir kod ve iki fazdan kurulan, uzaklığın *ve* iyonosferin birlikte yok olduğu bir kombinasyon gerekir. $P_1+aL_1+bL_2$ ifadesinin $a$ ve $b$ çarpanlarını belirleyelim. $M_1$ kodun hatası olmak üzere $P_1=\tilde\rho+I+M_1$ ve (14.2) ile koşullar şunlardır:

```math
\begin{aligned}
\text{uzaklık:}\quad&1+a+b=0\\
\text{iyonosfer:}\quad&1-a-\mu_2b=0 .
\end{aligned}
```

Birinci denklem $a=-1-b$ verir. Bunu ikincisine koyarsak $2+b-\mu_2b=0$, dolayısıyla $b=2/(\mu_2-1)$ bulunur. $k=2/(\mu_2-1)$ kısaltmasıyla sonuç şudur:

```math
MP_1=P_1-(1+k)\,L_1+k\,L_2=M_1+\text{sabit}. \tag{14.19}
```

İyonosfer gecikmesi $\mu_2I$ olan ikinci kod için aynı hesap, $\mu_2-a-\mu_2b=0$ koşuluyla, şunu verir:

```math
MP_2=P_2-\mu_2k\,L_1+(\mu_2k-1)\,L_2=M_2+\text{sabit}. \tag{14.20}
```

GPS L1/L2 için $k=3.09$, dolayısıyla $MP_1=P_1-4.09 L_1+3.09 L_2$ olur. Sabit, ambiguity'leri ve bias'ları içerir ve her slip'te değişir. Bu yüzden her arkın ortalaması çıkarılır; kalanın RMS'i kalite sayısıdır ([Estey ve Meertens, 1999][estey-meertens-1999]). Fazların gürültüsü $\sqrt{4.09^2+3.09^2}=5.1$ çarpanıyla girer; bu, kodun yanında küçük kalan yaklaşık 1 ile 2 cm arası bir değerdir.

Ortalama çıkarıldığı için kod hatasının sabit kısmı kaybolur. $MP$, hatanın bir ark içinde ne kadar *değiştiğini* gösterir. Kısa arklar fazla iyi değerler verir.

Aynı büyüklüğün başka bir biçimi *code-minus-carrier* (kod eksi taşıyıcı) kombinasyonudur, (8.29). İki fazdan bulunan gecikme, bir sabit farkla $I=(L_1-L_2)/(\mu_2-1)$, kod ile fazın farkına, yani $P_b-L_1=(\mu_b+1) I+M_b+\text{sabit}$ ifadesine konur:

```math
M_b+\text{sabit}=P_b-L_1-(\mu_b+1)\,\frac{L_1-L_2}{\mu_2-1} . \tag{14.21}
```

Bu, herhangi bir $b$ bandının kodu için geçerlidir. $b=1$ için (14.19)'un kendisidir; $\mu_1=1$ konunca bu görülür. Bu yolla ölçülen hatalar kodları ağırlıklandırmak için kullanılabilir (4.13 kısmı).

**Gerçek bir dosya.** Zimmerwald istasyonunun üç saati, 2024-04-09, GPS, 30 saniyede bir; depodaki test verisinden:

```python
from pygnsslab import io
from pygnsslab.coords import azimuth_elevation
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.observables import select_signals
from pygnsslab.preprocess.quality import quality_check

obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
q = quality_check(obs)
g = q.systems["G"]
print(f"completeness {100 * q.completeness:.0f} %, {g.total_obs} observations, {g.total_slips} slips, MP1 {g.mp1_rms:.2f} m, MP2 {g.mp2_rms:.2f} m")

sig = select_signals(obs, "G", require_phase=True)
slip, _ = detect_cycle_slips(obs.epochs, sig.code, sig.phase, sig.lli, sig.freq)
eph, here = BroadcastEphemeris(io.read_rinex_nav("tests/data/brdc1000.24n.gz")), obs.header.approx_position
elevation = np.array([azimuth_elevation(here, eph.state(list(sig.sats), t_, -0.075)[0])[1] for t_ in obs.epochs])
high, seen = np.degrees(elevation) >= 10.0, np.isfinite(sig.phase).all(axis=2) & np.isfinite(sig.code).all(axis=2)
later = slip & (np.cumsum(slip, axis=0) > 1)                                            # without the first arc of each satellite
print(f"above 10 degrees elevation: {(seen & high).sum()} observations, {(later & high).sum()} new arcs; below: {(seen & ~high).sum()} and {(later & ~high).sum()}")
k2 = 2.0 / (mu2 - 1.0)
mp1 = sig.code[:, :, 0] - (1 + k2) * sig.phase[:, :, 0] + k2 * sig.phase[:, :, 1]       # (14.19)
arc = np.cumsum(slip, axis=0)
for s in range(mp1.shape[1]):                                                           # subtract the mean of each arc
    for a_ in np.unique(arc[:, s]):
        m = (arc[:, s] == a_) & np.isfinite(mp1[:, s])
        mp1[m, s] = mp1[m, s] - mp1[m, s].mean() if m.sum() >= 20 else np.nan
print("C/N0 [dB-Hz]   observations   RMS of the code error [m]")
for low in range(30, 55, 5):
    m = (sig.snr[:, :, 0] >= low) & (sig.snr[:, :, 0] < low + 5) & np.isfinite(mp1)
    print(f"{low:4d} to {low + 5:d}   {m.sum():11d}   {np.sqrt(np.mean(mp1[m]**2)):16.2f}")
```

```text
completeness 100 %, 3629 observations, 43 slips, MP1 0.27 m, MP2 0.33 m
above 10 degrees elevation: 3165 observations, 4 new arcs; below: 464 and 40
C/N0 [dB-Hz]   observations   RMS of the code error [m]
  30 to 35            93               0.55
  35 to 40           723               0.42
  40 to 45           701               0.27
  45 to 50          1298               0.14
  50 to 55           661               0.13
```

Slip başına 84 ölçü, iyi bir istasyon için az görünür. Ama slip'lerin neredeyse hepsi, bir yükseklik açısı sınırının zaten attığı 10° altındaki uyduların zayıf sinyallerine aittir. (44 yeni arktan biri bir veri boşluğundan sonra gelir ve slip sayılmaz.) Bu sınırın üzerinde 790 ölçüde bir yeni ark vardır; sinyali en güçlü olan ve üç saat izlenen dört uyduda ise hiç yoktur.

![Zimmerwald istasyonunda L1 kodunun hatasının sinyal gücüne göre değişimi](figures/ch14-code-noise.svg)

*Şekil 14.4. pygnsslab ile ölçülmüştür: Zimmerwald'da bütün uyduların L1 kod hatası (14.19), sinyal gücüne göre. Turuncu: 2 dB'lik adımlarla RMS. Kesikli çizgi, yalnız alıcı gürültüsü olsaydı izlenecek olan, 6 dB'de 2 katlık değişimi gösterir; 40 dB-Hz'de veriye uydurulmuştur.*

En zayıf sinyallerin kodları, en güçlülerinkinden dört kat daha az doğrudur. Gürültü yasası genel eğilimi açıklar, ama bu 20 dB'lik fark için 10 kat öngörürdü. Güçlü uçta, sinyal gücüne bağlı olmayan yansımalar ve yavaş değişimler kalır. Zayıf uçta ise kısa arkların çıkarılan ortalaması değerleri fazla küçültür.

## 14.11 İki alıcının epokları

Bağıl konumlama, iki alıcının *aynı anda* yaptığı ölçüleri karşılaştırır ([18. bölüm](18-baselines.md), 18.10 kısmı). Referans istasyonları saatlerini ayarlı tutar ve tam saniyelerde ölçer. Basit alıcılar bunu yapmaz; dosyalarında 10:00:00.996 gibi zamanlar bulunur. Eşit zamanlar arayan bir program hiçbir şey bulamaz.

Zamanı yuvarlayabilir miyiz? Düzeltme yapmadan, hayır. Uyduya olan uzaklığın değişim hızı 800 m/s'ye kadar çıkar; 4 ms'lik bir kayma 3 m demektir. Ama zaman etiketi ve ölçü *aynı* saatle yapılır. Pseudorange, alınma anındaki alıcı saati okuması $t_r$ ile sinyalin gönderilme anı $t^s$ arasındaki farktır: $P=c (t_r-t^s)$. Saatin $t_r$ yerine $t_r-\delta$ gösterdiğini kabul edersek *aynı* olayın, yani aynı sinyalin aynı gerçek anda alınmasının ölçüleri şöyle olur:

```math
P'=P-c\,\delta,\qquad \phi'=\phi-f\,\delta\ \text{(çevrim)},\qquad t_r'=t_r-\delta . \tag{14.22}
```

Sinyalin gönderilme anı, $t_r'-P'/c=t_r-P/c$, olması gerektiği gibi değişmemiştir. Hiçbir şey enterpolasyonla bulunmaz, hiçbir şey kaybolmaz. Yalnızca alıcı saatinin sıfırını kaydırmış olduk; bunu kestirilen saat hatası üstlenir. Fazda aynı $\delta$ süresi $f\delta$ çevrime karşılık gelir; metre cinsinden iki düzeltme eşittir.

Bu yolla onarılamayan, gerçekten başka bir anda ölçü yapmış bir alıcıdır. (14.22)'den sonra da *gerçek* alınma anları iki alıcı arasında saat hatası kadar farklıdır. Birkaç milisaniyelik bir hatanın statik bir alıcıya etkisi yoktur. Hareket eden bir anten ise başka bir yerdeydi: 20 m/s hızda ve 50 ms'de bu bir metre eder. Bu yüzden kaydırma 50 ms ile sınırlıdır ve hızlı araçlarda
konum, gerçek alınma anına ($t_r-dt_r$) ait sayılmalıdır.

## 14.12 İyonosfer hareketliyken

Geometry-free testi, iyonosferin düzgün değiştiğini varsayar. Jeomanyetik bir fırtınada ve akşamları ekvator yakınında böyle değildir. İsveç'in kuzeyindeki Kiruna'da 11 Mayıs 2024'te (14.5) test niceliği, hiç slip olmadığı hâlde 30 saniyelik adımların % 15'inde 10 cm'yi aştı. Test o zaman iki hatayı birden yapar. İyonosferi slip sanır; (14.6)'daki yürüyen saçılım büyüdükçe de tek çevrimlik gerçek slip'leri görmez olur.

![İki olay sırasında geometry-free faz ve ionosphere-free fazın seviyesi, saniyede bir değer](figures/ch14-seconds.svg)

*Şekil 14.5. Saniyede bir ölçüyle gözlenen iki olay. Düşey çizgiler, 30 saniyelik bir dosyanın epoklarıdır. Üstte: geometry-free faz. Altta: uzaklık ve saatlerden arındırılmış ionosphere-free faz. Solda: geometry-free faz dokuz saniyede 95 cm yükselir, ionosphere-free faz ise aynı kalır; bu iyonosferdir, slip değildir. Sağda: geometry-free fazda olağan dışı bir şey görülmez, ionosphere-free faz ise 40 cm düşer; bu, L2'de bir çevrimlik bir slip'tir ve alıcıda yaklaşık 20 saniyede gelişir.*

**Öteki kombinasyon.** Ionosphere-free faz iyonosferi (birinci mertebede) bilmez, ama uzaklığı ve saatleri içerir. PPP'de bu bir engel değildir, çünkü hassas yörüngeler ve uydu saatleri elimizdedir. Hesaplanabilen her şeyi çıkarırız:

```math
\ell^s=L_{IF}^s-\left(\rho^s-c\,dt^s+T^s+\lambda_{IF}\,w^s\right)-c\,dt_r+(\mathbf u^s)^\top\mathbf d . \tag{14.23}
```

$T$ troposferin bir modelden gelen gecikmesi, $w$ da wind-up'tır ([11. bölüm](11-antennas.md)). Son iki terim alıcının saati ve, alıcı hareketliyse, varsayılan konuma göre $\mathbf d$ yer değiştirmesidir. Bunlar bütün uydular için aynı bilinmeyenlerdir; epoktan epoka değişimleri, 14.6 kısmındaki gibi fazlardan bulunur. Geriye ambiguity kalır: bir iki santimetre içinde sabit duran ve her slip'te şu kadar atlayan bir **seviye** (level):

```math
\Delta\ell=\frac{c\,(f_1n_1-f_2n_2)}{f_1^2-f_2^2} , \tag{14.24}
```

Bu, 14.5 kısmındaki tablonun son sütunudur: L1'de bir çevrim için 48 cm, L2'de bir çevrim için 38 cm, ikisinde birer çevrim için 11 cm. Galileo E1/E5a için bunlar 43, 32 ve 11 cm'dir.

**Konum ne kadar iyi bilinmelidir?** İki epok arasında uydunun doğrultusu $\Delta\mathbf u$ kadar döner; bu, GPS için 30 saniyede yaklaşık $4\times10^{-3}$ rad'dır. Varsayılan konumdaki bir $\mathbf b$ hatası seviyeyi $\Delta\mathbf u^\top\mathbf b$ kadar, yani bir metre için 4 mm değiştirir. Demek ki koddan bulunan konum, hele birçok epokun ortalaması alınınca, yeterince iyidir. Hareketli bir alıcının iki epok arasındaki yer değiştirmesi ise fazlardan gelir.

**Seviyenin göstermediği.** (4, 5) çifti seviyeyi yalnızca 5 cm değiştirir. Ama wide-lane'i bir çevrim değiştirir ve olası slip'ten önceki ve sonraki birkaç epokun *ortalamasında* bir çevrim kolayca görülür. [Cai vd. (2013)][cai-2013], hareketli bir iyonosferde küçük slip'leri bulmak için bu biçimde ileri ve geri ortalama alır. Önceki $n$ ve sonraki $m$ epok ile ortalamaların farkının standart sapması şöyledir:

```math
\sigma_\Delta=\sigma_{MW}\sqrt{\frac kn+\frac km} , \tag{14.25}
```

Bağımsız hatalarda $k=1$ olur. Yansımalar yavaş değişir, bu yüzden komşu değerler birbirine benzer; yazılım bunların yalnız üçte birini sayar, yani $k=3$ alır. Ortalamanın adım atması tek başına yetmez, çünkü kodun yavaş hataları da adımlar oluşturur. Wide-lane'i *ve* seviyeyi *ve*, iyonosfer izin verdiği ölçüde, geometry-free fazı açıklayan iki tam sayı bulunmalıdır.

```python
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips
from pygnsslab.preprocess.phase_levels import ionosphere_free

f1, f2 = systems["GPS L1/L2"]
lam1, lam2, mu2 = C / f1, C / f2, (f1 / f2)**2
rng = np.random.default_rng(11)
rate = np.convolve(rng.normal(0, 0.45, 162), np.ones(3) / 3, "valid")    # change of the delay on L1 in 30 s [m]
iono = 8.0 + np.cumsum(rate)
L = np.column_stack([-iono, -mu2 * iono]) + 0.003 * rng.normal(size=(160, 2))     # phases without distance and clocks
P = np.column_stack([iono, mu2 * iono]) + 0.3 * rng.normal(size=(160, 2))
for epoch, n1, n2 in ((60, 0, 1), (110, 4, 5)):
    L[epoch:] += (lam1 * n1, lam2 * n2)

freq = np.array([[f1, f2]])
gf = L[:, 0] - L[:, 1]
level = ionosphere_free(L[:, None, :], freq)                              # (14.23), distance and clocks are known
mw = ((f1 * L[:, 0] - f2 * L[:, 1]) / (f1 - f2) - (f1 * P[:, 0] + f2 * P[:, 1]) / (f1 + f2)) / (C / (f1 - f2))
print("epoch   geometry-free, (14.5) [m]   change of the level [m]   MW: mean of 15 epochs after minus before")
for k in (59, 60, 61, 109, 110, 111):
    print(f"{k:5d}   {gf[k] - 2 * gf[k - 1] + gf[k - 2]:25.3f}   {level[k, 0] - level[k - 1, 0]:23.3f}   {mw[k:k + 15].mean() - mw[k - 15:k].mean():39.2f}")

epochs = np.datetime64("2024-05-11T00:00", "ns") + np.arange(160) * np.timedelta64(30, "s")
data = epochs, P[:, None, :], L[:, None, :], np.zeros((160, 1, 2), int), freq
usual, _ = detect_cycle_slips(*data)
new, _ = detect_cycle_slips(*data, SlipConfig(detector="ionosphere-free"), level=level, piece=np.zeros(160, int))
print("arcs start, geometry-free test:  ", np.where(usual[:, 0])[0])
print("arcs start, ionosphere-free test:", np.where(new[:, 0])[0])
```

```text
epoch   geometry-free, (14.5) [m]   change of the level [m]   MW: mean of 15 epochs after minus before
   59                       0.247                     0.004                                     -1.01
   60                      -0.325                    -0.386                                     -1.06
   61                       0.270                    -0.005                                     -0.98
  109                       0.061                    -0.008                                     -0.95
  110                      -0.113                     0.044                                     -1.02
  111                       0.337                     0.001                                     -0.89
arcs start, geometry-free test:   [ 0  1  3  6  8 10 14]
arcs start, ionosphere-free test: [  0  60 110]
```

Simüle edilen fırtınada L1'deki gecikme 30 saniyede yaklaşık 25 cm değişir. Alışılmış test ilk yedi dakikada yedi ark başlatır. Ondan sonra sınırı büyümüştür ve iki gerçek slip'i de kaçırır. Yeni test tam bu ikisini bulur: birincisini seviyede, ikincisini, yani (4, 5) çiftini, wide-lane'de. İkincisi olabilirliğin sınırına yakındır: aynı büyüklükte başka rastgele sayılarla bazen kaçar.

**Bir uydu fazla kötü olabilir.** Ekvator yakınındaki kuvvetli sintilasyonda alıcı, bazı uyduların fazını neredeyse her epokta kaybeder. Sınır saçılımla birlikte durmadan büyüseydi böyle bir uydu yalnızca gürültülü sayılır, bütün slip'leri de kabul edilirdi. Bu yüzden sınır yaklaşık 15 cm'yi hiç aşmamalıdır; bu, tek frekanstaki bir çevrimin yol açtığı en küçük atlamanın yarısından azdır. Arklar o zaman kullanılamayacak kadar kısalır; doğrusu da budur.

**Hangi uyduydu?** Yedi ya da daha çok uyduyla, 14.7 kısmındaki arama atlayanı bulur. Altı uydulu hareketli bir alıcının redundancy'si ikidir. Bu, bir şeylerin yanlış olduğunu gösterir ama hangi uydunun yanlış olduğunu göstermez. Burada yine wide-lane yardım eder: wide-lane'i adım atan uydu dışarıda bırakılır; öteki beşi uyuşuyorsa doğru uydu bulunmuştur.

**Ne kazandırır?** Jeomanyetik fırtınalı ya da ekvator yakınındaki, sınırların seçiminde kullanılmamış 26 istasyon-gününde 602 slip vardı. 14.3 ve 14.4 kısımlarındaki test bunların 472'sini buldu ve 11315 yanlış alarm verdi. Seviyeyle yapılan test 597'sini buldu ve bir yanlış alarm verdi. Konumdaki fark daha küçüktür, çünkü filtre birçok slip'i kendisi bulur (14.8 kısmı); bu fark uydu sayısına bağlıdır. Hareketli sayılan bir alıcının yükseklik hatasının RMS'i, GPS ve Galileo birlikteyken 23.5 mm'den 20.7 mm'ye, yalnız Galileo ile 29.4 mm'den 24.2 mm'ye, yalnız GPS ile 53.5 mm'den 28.6 mm'ye indi.

## 14.13 Sık yapılan hatalar

* **Veriyi seyreltip slip'leri sonra aramak.** 30 s'de görülen bir slip, 5 dakikada iyonosferin içinde kaybolur. Ayrıca alıcının, atılan bir epoka koyduğu işaret de yitirilir.
* **Bir slip'i outlier sanmak.** Bir epoku dışarıda bırakmak yardım etmez; atlama kalır.
* **Yalnız loss-of-lock işaretlerine güvenmek** ya da onları hiç dikkate almamak.
* **Eşikleri fazla dar seçmek.** Yüzlerce kısa ark, filtrenin sonradan bulacağı gözden kaçmış tek bir slip'ten daha çok zarar verir, çünkü hiçbir ambiguity öğrenilemez.
* **"Çok slip'i var" diye bir uydu sistemini çıkarmak**, hem de eşikler denetlenmeden. Dalga boyları ve kodun gürültüsü farklıdır.
* **Her şey uyuşana kadar outlier atmak.** Sonunda dört uydu her zaman uyuşur.
* **Uzunlukları çok farklı arkların multipath sayılarını karşılaştırmak.**

## Özet

* Cycle slip, fazda tam sayıda çevrimlik bir atlamadır. Bir uydunun verisini arklara böler ve her ark kendi ambiguity'sini alır.
* Geometry-free kombinasyon $L_1-L_2$ yalnız iyonosferi ve ambiguity'leri içerir. İyonosferin trendi öngörüldükten sonra, aralık kısaysa bir çevrimlik slip'leri gösterir. Eşik yaklaşık 4 cm.
* Melbourne-Wübbena kombinasyonu $n_1-n_2$ kadar atlar; geometriden ve iyonosferden bağımsızdır, ama kodun gürültüsünü içerir. Eşik yaklaşık 2 çevrim.
* GPS L1/L2'de (4, 3) ve (5, 4) gibi çiftler ikisinden de kaçar. Ionosphere-free fazı 0.8 ile 0.9 m arası değiştirirler ve filtrenin residual'larında bulunurlar.
* Hareketli bir iyonosferde geometry-free testi iki yönde de yanılır. Yörüngeler ve uydu saatleri bilinince ionosphere-free faz, tek frekanstaki bir çevrimde 30 ile 50 cm arası atlayan bir seviyeye dönüşür. Seviyeyi neredeyse hiç değiştirmeyen birkaç çift, önceki ve sonraki ortalama wide-lane'de bulunur.
* Tek frekansta bütün fazların iki epok arasındaki değişimleri karşılaştırılır. Bir grup dışarıda bırakıldıktan sonraki residual'lar: $\mathbf r'=\mathbf r-\mathbf M_{:,S}\mathbf M_{SS}^{-1}\mathbf r_S$; slip'lerin büyüklüğü: $\hat{\mathbf s}=\mathbf M_{SS}^{-1}\mathbf r_S$.
* En kötü ölçüyü tekrar tekrar çıkarmak iyi ölçüleri de atabilir. Çelişkiyi açıklayan en küçük grubu arayın, redundancy'nin en az iki olmasını isteyin, böyle bir grup yoksa yeniden başlayın.
* Uymayan bir faz yeni bir ambiguity alır; uymayan bir kod dışarıda bırakılır.
* Ölçü türlerinden yalnız birinde olan $n$ ms'lik saat atlamaları, bütün uydular $n\cdot299\ 792.458$ m atladığı için tanınır. Onarım hatasızdır.
* Kod hatası, $k=2/(\mu_2-1)$ olmak üzere $MP_1=P_1-(1+k)L_1+kL_2$ büyüklüğünde, ark başına bir sabit farkla görülür.
* Kod ve faz da onlarla birlikte kaydırılırsa zaman etiketleri kaydırılabilir, $P'=P-c\delta$.

## Alıştırmalar

**14.1** L1 fazında $-2$, L2 fazında $-1$ çevrimlik slip oluyor. Geometry-free, Melbourne-Wübbena ve ionosphere-free kombinasyonlar ne kadar atlar (GPS)?

**14.2** Galileo E1/E5b (1575.42 ve 1207.14 MHz) için $f_1/f_2$ oranının küçük sayılarla yaklaşımlarını bulun. 10 çevrime kadar olan slip çiftlerinden hangisini geometry-free kombinasyon en kötü görür? Melbourne-Wübbena onu gösterir mi?

**14.3** L1'deki iyonosfer gecikmesi düzenli olarak 1.5 mm/s büyüyor. $L_{GF}$ (GPS L1/L2) 1, 30 ve 300 s'de ne kadar değişir? Test büyüklüğü (14.5) ne kadardır? Şimdi değişim hızı $10^{-6}\ \mathrm m/\mathrm s^2$ ile değişiyor. O zaman (14.5) ne olur?

**14.4** Üçüncü bir $f_3$ frekansındaki kod ile $f_1$ ve $f_2$'deki fazlar için (14.19)'a karşılık gelen kombinasyonu türetin. Sonucu (14.21) ile denetleyin.

**14.5** Yalnız $i$ ölçüsünde geçen bir bilinmeyen eklemenin, öteki bilinmeyenler üzerinde $i$ ölçüsünü dışarıda bırakmakla aynı etkiyi yaptığını kanıtlayın. İndirgenmiş normal denklemleri (4.32) kullanın.

**14.6** Hareketli bir alıcı yedi uydu ölçüyor. İkisinde slip olmuş. Aramanın neden pes etmek zorunda kaldığını redundancy ile açıklayın. Alıcı duruyorsa ne değişir?

**14.7** Kanal numarası $k$ olan bir GLONASS uydusu $1602+0.5625 k$ MHz frekansında yayın yapar. Bir milisaniye kaç çevrimdir? Hangi $k$ için tam sayı değildir? Bu, 14.9 kısmındaki onarım için bir sorun mudur? Atlamaları onarılmayan bir alıcı için?

**14.8** (Bilgisayar) $n=8$ uydunun faz değişimlerini 5 mm gürültüyle ve bir ile üç çevrim arasında iki slip'le, hareketli ve statik bir alıcı için simüle edin. En küçük grubu arama yöntemi (`time_difference_slips` fonksiyonu ya da kendi yazdığınız), 8.5 cm'lik eşikle doğru çifti ne sıklıkta bulur? $n=12$ olursa ne değişir?

## Nerede kullanılıyor

* `preprocess/cycle_slip.py`: `detect_cycle_slips`, 14.3 ve 14.4 kısımlarını `SlipConfig` sınırlarıyla uygular (4 cm + saniyede 0.1 mm, yürüyen saçılımın 4 katı, Melbourne-Wübbena için 4 sigma ve en az 1.8 çevrim). Yürüyen saçılım 1.5 cm ile başlar; bu yüzden bir uydunun ilk epoklarında sınır 6 cm'dir ve (1, 1) slip'i geçebilir. 180 s'den uzun (en az 2.5 örnekleme aralığı) bir boşluk yeni bir ark başlatır, üç epoktan kısa arklar kullanılmaz. Bir arkın ilk adımında geometry-free testinin
  sınırına 10 cm eklenir. Epokları arasında 45 s'den fazla olan veride (14.7)'deki gibi ileriye bakar. Slip'ler onarılmaz. Hesap motorları kendi işledikleri epoklarda arar; `SlipConfig(full_rate=True)` ile dosya seyreltilmeden önce bütün epoklarında ararlar (`FullRate`, `carry_slips`).
* `detect_arcs_single` ve `time_difference_slips`: 14.6 ve 14.7 kısımları. Sınır, 7 cm artı aralığın saniyesi başına 0.5 mm ya da uydunun yürüyen saçılımının dört katıdır. Uyumsuzluklar bütün uydular için eşit ağırlık kullanır. `ppp_uc.py` tek frekans işlerken onu en az beş ortak uyduyla (statik alıcıda üç) çağırır ve iki epoku da aynı konuma indirger (14.15). Kod eksi faz yalnız 15 m'den büyük atlamalar için kullanılır.
* `preprocess/phase_levels.py`: 14.12 kısmı; (14.23) için `PhaseLevels`, testler için `ionosphere_free_detector`. İki PPP motoru, iki ya da daha çok frekansta onu varsayılan olarak kullanır; `SlipConfig(detector="geometry-free")` ya da `--set slip.detector=geometry-free`, bazların kullandığı 14.3 ve 14.4 kısımlarındaki testleri seçer. Slip, seviyenin olağan değişiminin beş katından büyük, ama en az 7 ve en çok 15 cm olan bir atlamasıdır; ya da ortalama wide-lane'in
  (öncesinde ve sonrasında en çok 450 saniye) 0.6 çevrimden ve (14.25)'in beş katından büyük bir adımıdır. Dışarı atlayıp geri dönen bir ila üç epok kullanılmaz. Seviyenin bilinmediği yerde, örneğin yörünge yoksa ya da 5° yüksekliğin altında, 14.3 ve 14.4 kısımlarındaki test geçerlidir.
* `detect_clock_jumps`, `repair_clock_jumps`: 14.9 kısmı; bütün hesap motorlarında vardır ve varsayılan olarak açıktır.
* `positioning/ppp.py`, `ppp_uc.py`, `relative.py`: güncellemeden sonra $k=4$ ve 3 m (kod) ile 3 cm (faz; bazlarda 2 cm) alt sınırlarıyla test, epok başına en çok sekiz ret. Residual, ölçünün standart sapmasına bölünür. Uncombined hesap motoru yalnız etkilenen frekansın ambiguity'sini, baz motoru iki frekansınkini de yeniden kurar.
* `preprocess/quality.py`: 14.10 kısmındaki sayılar (`pygnsslab qc`); `positioning/weighting.py`: (14.21).
* `io/rinex_obs.py` içindeki `ObsData.align_epochs`: 14.11 kısmı, 50 ms sınırıyla. Yalnız istenirse yapılır (`--align-epochs`).

## Okuma önerileri

* [Blewitt (1990)][blewitt-1990], iki kombinasyonla otomatik veri ayıklama algoritması.
* [Melbourne (1985)][melbourne-1985] ve [Wübbena (1985)][wubbena-1985], kod ve fazdan kurulan wide-lane kombinasyonunun kaynağı.
* [Cai vd. (2013)][cai-2013], önceki ve sonraki wide-lane ortalamalarıyla, hareketli bir iyonosferde bir çevrimlik slip'ler.
* [Estey ve Meertens (1999)][estey-meertens-1999], GPS verisinin kalite sayıları ve multipath kombinasyonları.
* [Baarda (1968)][baarda-1968], hataların bulunabilirliğinin sınırları.
* [Romero (2020)][romero-2020], loss-of-lock indicator'ı da içeren RINEX formatı.

[baarda-1968]: appendix-e-bibliography.md#baarda-1968
[blewitt-1990]: appendix-e-bibliography.md#blewitt-1990
[cai-2013]: appendix-e-bibliography.md#cai-2013
[estey-meertens-1999]: appendix-e-bibliography.md#estey-meertens-1999
[guo-zhang-2014]: appendix-e-bibliography.md#guo-zhang-2014
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[romero-2020]: appendix-e-bibliography.md#romero-2020
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
