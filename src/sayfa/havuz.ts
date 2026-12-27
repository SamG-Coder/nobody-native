/** Açılışın ağır işlerini (hesap.ts) birkaç işçiye dağıtır. */
import type { IsAdi, IsIleti, Isler, IsSonuc } from './hesap.ts';

/** İşçileri sayfa açar, buraya kapıları gelir: işçinin içinden işçi açmak diskten açılan sayfada (file://) yasak. */
export class Havuz {
  private bos: MessagePort[]; private sira: { once: boolean; i: IsIleti; tamam(v: unknown): void; olmaz(e: Error): void }[] = []; private no = 0; readonly sure: Record<string, number> = {};
  /** işçi sayısı */ readonly adet: number; constructor(kapilar: readonly MessagePort[]) { this.bos = [...kapilar].reverse(); this.adet = kapilar.length; }
  /** Aynı anda en çok bu kadar iş (usul açılış, usul.ts); yükselince bekleyenler hemen dağıtılır. */ sinir(n: number): void { this.enCok = n; this.yurut(); } private enCok = Infinity;
  /** `once`: sıradan işlerin önüne, kendi arasında geliş sırasıyla (açılışın uzun yolundaki işler). */
  is<A extends IsAdi>(ad: A, v: Isler[A][0], once = false): Promise<Isler[A][1]> {
    if (this.kapandi) return Promise.reject(new Error(`${ad}: hesap işçileri kapandı`)); return new Promise((tamam, olmaz) => { const s = { once, i: { no: this.no++, ad, v }, tamam: tamam as (v: unknown) => void, olmaz }, k = once ? this.sira.findIndex((q) => !q.once) : -1; if (k < 0) this.sira.push(s); else this.sira.splice(k, 0, s); this.yurut(); });
  }
  /** Bütün işler bitti (sırada da yok): işçiler ancak bundan sonra kapatılabilir. */ async bitti(): Promise<void> { do await new Promise((r) => setTimeout(r, 200)); while (this.sira.length || this.bos.length < this.adet); this.kapandi = true; } /** Sayfa işçileri kapatıyor: sonradan gelen iş hemen geri döner, isteyen kendisi yapar. */ private kapandi = false;
  private yurut(): void {
    while (this.bos.length && this.sira.length && this.adet - this.bos.length < this.enCok) {
      const w = this.bos.pop()!, s = this.sira.shift()!; w.onmessage = (e: MessageEvent<IsSonuc>) => { this.sure[`${s.i.ad}${s.i.no}${e.data.okundu ? '*' : ''}`] = Math.round(e.data.ms); this.bos.push(w); if (e.data.hata) s.olmaz(new Error(`${s.i.ad}: ${e.data.hata}`)); else s.tamam(e.data.v); this.yurut(); };
      w.postMessage(s.i); s.i = { no: s.i.no, ad: s.i.ad, v: null }; /* kopyası gitti: girdi (teller, baş) sıradaki iş gelene dek bellekte durmasın */
    }
  }
}
