# Temelden GNSS

Uydularla konum belirlemenin kuramı: en temel ilkeden tam sayı ambiguity'lere kadar, sıfırdan başlayan okurlar için.

Bu kitap kuramı anlatır. Yazılımın belgelerinden bağımsızdır: pygnsslab'ı hiç kurmadan okuyabilirsiniz ve öğrettikleri her GNSS programı için geçerlidir. pygnsslab'ın hesapladığı her şeyi kapsar; öyle ki kitabı okuyan,
yazılımın her adımını izleyebilir, sonuçlarını değerlendirebilir ve onu değiştirebilir. Her bölüm, içeriğinin nerede kullanıldığını söyleyen kısa bir kutuyla biter.

**Önceden bilmeniz gerekenler:** okul matematiği ve hesap yapma isteği. Vektörler, matrisler, türevler ve gereken az miktarda istatistik [ek A'da](appendix-a-mathematics.md) açıklanır; bir simge size yabancı geldiğinde oraya
bakın. Jeodezi, elektronik ya da programlama bilgisi varsayılmaz.

**Kaynaklar.** Metindeki ([Marini, 1972][marini-1972]) gibi bir atıf sizi [kaynakçadaki](appendix-e-bibliography.md) girdisine götürür; orada o çalışmayı kullanan bütün kısımlar yazılıdır. Atıfsız ifadeler ya kitapta türetilmiş,
ya örneklerinde hesaplanmış ya da pygnsslab ile ölçülmüştür; son durumda ilgili çalışmanın adı verilir.

## İçindekiler

**I. Kısım: Temeller**

1. [Uydularla konum belirleme: temel düşünce](01-the-idea.md)
2. [Zaman](02-time.md)
3. [Koordinatlar ve referans çerçeveleri](03-coordinates.md)
4. [En küçük kareler](04-least-squares.md)
5. [Filtreleme ve smoothing](05-kalman-filter.md)

**II. Kısım: Uydular ve sinyaller**

6. [Sinyaller ve ölçüler](06-signals.md)
7. [Uydular nerede](07-orbits.md)
8. [Gözlem denklemleri ve kombinasyonlar](08-observation-equations.md)

**III. Kısım: Sinyali bozanlar**

9. [Troposfer](09-troposphere.md)
10. [İyonosfer](10-ionosphere.md)
11. [Antenler, duruş, wind-up ve multipath](11-antennas.md)
12. [Dünya katı değildir: gelgitler ve yükleme](12-tides.md)

**IV. Kısım: Konum belirleme**

13. [Tek noktadan konum belirleme ve hız](13-single-point-positioning.md)
14. [Cycle slip'ler, saat atlamaları ve outlier'lar](14-data-quality.md)
15. [Precise point positioning (PPP)](15-precise-point-positioning.md)
16. [Uncombined işleme ve tek frekans](16-uncombined-ppp.md)
17. [Tam sayı ambiguity'ler](17-integer-ambiguities.md)
18. [Bazlar](18-baselines.md)
19. [PPP'de tam sayı ambiguity'ler](19-ppp-ar.md)
20. [GLONASS ve öteki özel durumlar](20-glonass.md)
21. [Ağ RTK'sı](21-network-rtk.md)
22. [Ağ dengelemesi](22-network-adjustment.md)

**V. Kısım: Verinin anlattığı başka şeyler**

23. [Su buharı ve elektron içeriği](23-atmosphere-sounding.md)
24. [Yıllar içinde koordinatlar](24-time-series.md)

**VI. Kısım. Başka sensörlerle birlikte**

25. [Uydular ve ataletsel sensörler](25-inertial-sensors.md)

**Ekler**

* A. [Matematik araçları](appendix-a-mathematics.md)
* B. [Sabitler, frekanslar ve büyüklük mertebeleri](appendix-b-constants.md)
* C. [Sözlük](appendix-c-glossary.md)
* D. [Alıştırmaların çözümleri](appendix-d-solutions.md)
* E. [Kaynakça](appendix-e-bibliography.md)

## Nasıl okunmalı

* **Sıfırdan başlıyorsanız:** sırayla. Her bölüm yalnızca kendinden öncekilerin tanıttıklarını kullanır.
* **Ölçme bilgisi ya da istatistik biliyorsanız:** gösterim için 1 ile 4 arasındaki bölümlere göz atın, 5 ile 8 arasını okuyun, sonra ilginizi çekene geçin.
* **Tek bir yöntem istiyorsanız:** onun bölümünden başlayın; ilk satırlar hangi bölümlere dayandığını söyler.

Her bölümün biçimi aynıdır: yanıtladığı soru, türetmelerin bütün adımlarıyla açıklama, elle ya da birkaç satır Python ile hesaplanan sayılar, özet, alıştırmalar (çözümleri ek D'de) ve içeriğin pygnsslab'da nerede kullanıldığı.

Aksi belirtilmedikçe Python örneklerine yalnızca NumPy (2.0 ya da daha yeni sürüm) gerekir. Altlarında yazan sayılar elle girilmemiştir: bir test her örneği çalıştırır ve çıktısını karşılaştırır (`python theory/check_examples.py`).

## Gösterim

Aynı simge bütün bölümlerde aynı anlama gelir.

| simge | anlamı | birim |
|---|---|---|
| $c$ | boşlukta ışık hızı, 299 792 458 | m/s |
| $s$ (üstte), $r$ (altta), $j$ (altta) | uydu, alıcı, frekans; $P^s_{r,j}$'deki gibi; açık olduğu yerde yazılmaz | |
| $\mathbf r_r,\ \mathbf r^s$ | alıcının ve uydunun konumu | m |
| $\rho$ | alıcı (alınma anında) ile uydu (gönderilme anında) arasındaki geometrik uzaklık | m |
| $\mathbf u$ | alıcıdan uyduya yönelen birim vektör | |
| $E,\ z=90^\circ-E,\ \alpha$ | uydunun yükseklik açısı, zenit açısı, azimutu (kuzeyden saat yönünde) | rad |
| $\varphi,\ \lambda_g,\ h$ | jeodezik enlem, boylam, elipsoit yüksekliği | rad, m |
| $f_j,\ \lambda_j=c/f_j$ | taşıyıcı frekansı ve dalga boyu | Hz, m |
| $\mu_j=(f_1/f_j)^2$ | $j$ frekansındaki iyonosfer gecikmesinin 1. frekanstakine oranı | |
| $P_j$ | kod ölçüsü (pseudorange) | m |
| $\phi_j,\ L_j=\lambda_j\phi_j$ | çevrim ve metre cinsinden faz ölçüsü | çevrim, m |
| $D_j$ | Doppler ölçüsü | Hz |
| $dt_r,\ dt^s$ | alıcının ve uydunun saat hatası (pozitif: saat ileridir) | s |
| $T$ | uydu doğrultusundaki troposfer gecikmesi | m |
| $I$ | birinci frekansta kodun iyonosfer gecikmesi ($I>0$); faz aynı miktarda öne geçer | m |
| $N_j$ | tam sayı ambiguity | çevrim |
| $A_j$ | kestirilen ambiguity: $\lambda_j N_j$ artı faz bias'ları | m |
| $b_{r,j},\ b^s_j$ | alıcının ve uydunun kod bias'ları | m |
| $\beta_{r,j},\ \beta^s_j$ | alıcının ve uydunun faz bias'ları | m |
| $\omega$ | phase wind-up | çevrim |
| $\varepsilon$ | gürültü ve multipath | |
| $\mathbf y$ | ölçü vektörü | |
| $\mathbf x$ | bilinmeyenler vektörü (durum) | |
| $\mathbf A$ | tasarım matrisi, $\partial\mathbf y/\partial\mathbf x$ | |
| $\mathbf R$ | ölçülerin kovaryans matrisi; ağırlık matrisi $\mathbf W=\mathbf R^{-1}$ | |
| $\mathbf Q$ | kestirilen büyüklüklerin kovaryans matrisi, örneğin $\mathbf Q_{\hat x}$ | |
| $\boldsymbol\Phi,\ \mathbf S$ | bir filtrenin geçiş matrisi ve süreç gürültüsünün kovaryansı | |
| $\mathbf K$ | bir filtrenin kazanç matrisi | |
| $\hat{\ },\ \check{\ }$ | en küçük karelerle kestirilen (*float*) ve tam sayılarla *fixed*: $\hat{\mathbf x}$, $\check{\mathbf x}$ | |
| $\hat{\mathbf v}=\mathbf y-\mathbf A\hat{\mathbf x}$ | residual'lar | |
| $\sigma,\ \sigma_0^2$ | standart sapma, varyans faktörü | |

Vektörler küçük koyu harflerle, matrisler büyük koyu harflerle yazılır. İki alıcı arasındaki farklar $\Delta$, iki uydu arasındakiler $\nabla$, ikisi birden $\nabla\Delta$ ile gösterilir. GPS haftasının başından
sayılan zamanlara *hafta saniyesi* (seconds of week) denir.

[marini-1972]: appendix-e-bibliography.md#marini-1972
