/**
 * DERLEME SIRASI (açılış): bütün hatlar birden istenince birbirinin işlemcisini yer, en uzunu en geç biter. Açılışta en ağır hatlar (her yaşın derisi) hemen başlar, ötekiler onların yanında birkaçar birkaçar gider.
 * Saf: kartı bilmez. `Gpu` cihazın iki derleme işlevini buradan geçirir; kural verilmedikçe hiçbir şey bekletilmez (araçlar, ışıktan sonrası).
 */
export interface HatKural { /** metni bundan uzun olan ağır sayılır, harf */ agir: number; /** ağır hat sürer ya da beklenirken aynı anda en çok bu kadar hafif hat */ yan: number; /** aynı anda en çok bu kadar ağır hat (uzun olan önce) */ enAgir: number; /** istenecek ağır hat sayısı: onlar başlayana dek hafifler sınırlı gider */ beklenen: number; /** adı buna uyan ağır hat, metni kısa da olsa ötekilerden önce (yer azken) */ once?: RegExp }
interface Bekleyen { boy: number; ad: string; basla(): void }
export class HatSira {
  private kural: HatKural | null = null; private bekleyen: Bekleyen[] = []; private agir = 0; private hafif = 0; private gelen = 0; private biten = 0;
  /** Kuralı koyar; `null`: bekleyenlerin hepsi başlar, sonra gelen beklemez. */
  koy(k: HatKural | null): void { this.kural = k; this.dagit(); }
  iste<T>(boy: number, f: () => Promise<T>, /** gölgelendiricinin adı */ ad = ''): Promise<T> {
    const k = this.kural; if (k && boy > k.agir) this.gelen++; if (!k) return f();
    return new Promise<T>((tamam, olmaz) => { const a = boy > k.agir; this.bekleyen.push({ boy, ad, basla: () => { if (a) this.agir++; else this.hafif++; const b = (): void => { if (a) { this.agir--; this.biten++; } else this.hafif--; this.dagit(); }; let p: Promise<T>; try { p = f(); } catch (e) { b(); olmaz(e); return; } p.then((v) => { b(); tamam(v); }, (e) => { b(); olmaz(e); }); } }); this.dagit(); });
  }
  private dagit(): void {
    for (;;) {
      const k = this.kural, B = this.bekleyen, puan = (b: Bekleyen): number => b.boy + (k?.once?.test(b.ad) ? 1e7 : 0); if (!B.length) return; let i = 0;
      if (k) { i = -1; for (let j = 0; j < B.length; j++) if (B[j].boy > k.agir && this.agir < k.enAgir && (i < 0 || puan(B[j]) > puan(B[i]))) i = j; if (i < 0 && this.hafif < (this.agir > 0 || this.biten < k.beklenen ? k.yan : Infinity)) i = B.findIndex((b) => b.boy <= k.agir); /* geliş sırasıyla; uzunu önce denendi: derinin kısa pişirme hatları sona kaldı, deri 18 → 35. sn */ if (i < 0) return; }
      B.splice(i, 1)[0].basla();
    }
  }
}
/** Sahne işçisinin tek sırası. */ export const HATSIRA = new HatSira();
