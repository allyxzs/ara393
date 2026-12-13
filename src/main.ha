// ARA 393 — Sólitons em Hare.
// Equação de Korteweg–de Vries na convenção declarada
//     u_t + u·u_x + u_xxx = 0,
// cuja onda solitária é u = A·sech²(k(x − c·t)), com k = √(A/12)
// e velocidade c = A/3: mais alta, mais rápida e mais estreita.
//
// O núcleo é todo Hare: FFT iterativa própria, evolução
// pseudo-espectral com fator integrante (IFRK4) para a colisão de
// dois sólitons, invariantes analíticos e numéricos, dispersão
// linear, gráfico SVG, página HTML e API JSON.

use fmt;
use math;
use os;
use strconv;
use strings;

// ------------------------------------------------------------------
// Grade espectral: N pontos, domínio periódico de comprimento L,
// x em [−45, 45). Passo de tempo do IFRK4.
def N: size = 512;
def L: f64 = 90.0;
def DX: f64 = L / (N: f64);
def DT: f64 = 0.002;

let kw: [512]f64 = [0.0...];       // números de onda
let k3: [512]f64 = [0.0...];       // k³
let tw_re: [256]f64 = [0.0...];    // twiddles exp(−2πi·j/N)
let tw_im: [256]f64 = [0.0...];
let phase_re: [512]f64 = [0.0...]; // exp(i·k³·t)
let phase_im: [512]f64 = [0.0...];
let ehalf_re: [512]f64 = [0.0...]; // exp(i·k³·dt/2)
let ehalf_im: [512]f64 = [0.0...];
let efull_re: [512]f64 = [0.0...]; // exp(i·k³·dt)
let efull_im: [512]f64 = [0.0...];
let ezero_re: [512]f64 = [0.0...]; // 1 + 0i
let ezero_im: [512]f64 = [0.0...];

let vre: [512]f64 = [0.0...];      // estado v = exp(−i·k³·t)·û
let vim: [512]f64 = [0.0...];
let tre: [512]f64 = [0.0...];
let tim: [512]f64 = [0.0...];
let k1re: [512]f64 = [0.0...];
let k1im: [512]f64 = [0.0...];
let k2re: [512]f64 = [0.0...];
let k2im: [512]f64 = [0.0...];
let k3re: [512]f64 = [0.0...];
let k3im: [512]f64 = [0.0...];
let k4re: [512]f64 = [0.0...];
let k4im: [512]f64 = [0.0...];
let hre: [512]f64 = [0.0...];      // área de trabalho
let him: [512]f64 = [0.0...];
let phre: [512]f64 = [0.0...];     // fase do estágio RK
let phim: [512]f64 = [0.0...];
let ucur: [512]f64 = [0.0...];     // u(x) corrente
let snap0: [512]f64 = [0.0...];    // perfis da colisão
let snap1: [512]f64 = [0.0...];
let snap2: [512]f64 = [0.0...];
let uhat_ini_re: [512]f64 = [0.0...];
let uhat_ini_im: [512]f64 = [0.0...];
let uhat_fim_re: [512]f64 = [0.0...];
let uhat_fim_im: [512]f64 = [0.0...];

let tabelas_prontas: bool = false;

fn init_tabelas() void = {
	if (tabelas_prontas) {
		return;
	};
	for (let j = 0z; j < N; j += 1) {
		let m = (j: f64);
		if (j > N / 2) {
			m = (j: f64) - (N: f64);
		};
		kw[j] = 2.0 * math::PI * m / L;
		k3[j] = kw[j] * kw[j] * kw[j];
		ehalf_re[j] = math::cosf64(k3[j] * DT / 2.0);
		ehalf_im[j] = math::sinf64(k3[j] * DT / 2.0);
		efull_re[j] = math::cosf64(k3[j] * DT);
		efull_im[j] = math::sinf64(k3[j] * DT);
		ezero_re[j] = 1.0;
		ezero_im[j] = 0.0;
	};
	for (let j = 0z; j < N / 2; j += 1) {
		const ang = -2.0 * math::PI * (j: f64) / (N: f64);
		tw_re[j] = math::cosf64(ang);
		tw_im[j] = math::sinf64(ang);
	};
	tabelas_prontas = true;
};

// FFT iterativa radix-2 (Cooley–Tukey), no lugar.
fn fft(re: []f64, im: []f64, inversa: bool) void = {
	// reversão de bits (9 bits para N = 512)
	for (let i = 0z; i < N; i += 1) {
		let j = 0z;
		let v = i;
		for (let b = 0z; b < 9z; b += 1) {
			j = j * 2z + (v % 2z);
			v /= 2z;
		};
		if (i < j) {
			const tr = re[i];
			re[i] = re[j];
			re[j] = tr;
			const ti = im[i];
			im[i] = im[j];
			im[j] = ti;
		};
	};
	let tam = 2z;
	for (tam <= N) {
		const metade = tam / 2z;
		const passo = N / tam;
		for (let i = 0z; i < N; i += tam) {
			for (let j = 0z; j < metade; j += 1) {
				const idx = j * passo;
				const wr = tw_re[idx];
				let wi = tw_im[idx];
				if (inversa) {
					wi = -wi;
				};
				const a = i + j;
				const b = i + j + metade;
				const tr = wr * re[b] - wi * im[b];
				const ti = wr * im[b] + wi * re[b];
				re[b] = re[a] - tr;
				im[b] = im[a] - ti;
				re[a] += tr;
				im[a] += ti;
			};
		};
		tam *= 2z;
	};
	if (inversa) {
		for (let i = 0z; i < N; i += 1) {
			re[i] /= (N: f64);
			im[i] /= (N: f64);
		};
	};
};

// ------------------------------------------------------------------
// O sóliton isolado e seus invariantes analíticos.

fn kappa(a: f64) f64 = math::sqrtf64(a / 12.0);

fn velocidade(a: f64) f64 = a / 3.0;

fn sech2(z: f64) f64 = {
	// forma estável: sech²(z) = 4e/(1+e)², e = exp(−2|z|)
	const e = math::expf64(-2.0 * math::absf64(z));
	return 4.0 * e / ((1.0 + e) * (1.0 + e));
};

fn soliton(a: f64, x: f64, x0: f64) f64 =
	a * sech2(kappa(a) * (x - x0));

fn largura_fwhm(a: f64) f64 =
	2.0 * math::logf64(1.0 + math::sqrtf64(2.0)) / kappa(a);

// M = ∫u dx, P = ∫u² dx, H = ∫(u_x²/2 − u³/6) dx
fn massa(a: f64) f64 = 2.0 * a / kappa(a);

fn momento(a: f64) f64 = 4.0 * a * a / (3.0 * kappa(a));

fn energia(a: f64) f64 = {
	const k = kappa(a);
	return 8.0 * k * a * a / 15.0 - 8.0 * a * a * a / (45.0 * k);
};

type invariantes = struct {
	m: f64,
	p: f64,
	h: f64,
};

// Quadratura trapezoidal dos invariantes de um sóliton isolado.
fn invariantes_quadratura(a: f64) invariantes = {
	const k = kappa(a);
	const n = 9000z;
	const dx = 90.0 / (n: f64);
	let m = 0.0;
	let p = 0.0;
	let h = 0.0;
	for (let i = 0z; i <= n; i += 1) {
		const x = -45.0 + dx * (i: f64);
		const u = soliton(a, x, 0.0);
		const ux = -2.0 * k * a * sech2(k * x) * math::tanhf64(k * x);
		let w = 1.0;
		if (i == 0z || i == n) {
			w = 0.5;
		};
		m += w * u;
		p += w * u * u;
		h += w * (ux * ux / 2.0 - u * u * u / 6.0);
	};
	return invariantes { m = m * dx, p = p * dx, h = h * dx };
};

// ------------------------------------------------------------------
// Evolução pseudo-espectral com fator integrante (IFRK4):
// û_t = i·k³·û − (i·k/2)·FFT(u²), v = exp(−i·k³·t)·û,
// regra dos 2/3 contra aliasing.

fn rhs(inre: []f64, inim: []f64, multre: []f64, multim: []f64,
		outre: []f64, outim: []f64) void = {
	for (let j = 0z; j < N; j += 1) {
		phre[j] = phase_re[j] * multre[j] - phase_im[j] * multim[j];
		phim[j] = phase_re[j] * multim[j] + phase_im[j] * multre[j];
		hre[j] = phre[j] * inre[j] - phim[j] * inim[j];
		him[j] = phre[j] * inim[j] + phim[j] * inre[j];
	};
	fft(hre[..], him[..], true);
	for (let j = 0z; j < N; j += 1) {
		const u = hre[j];
		hre[j] = u * u;
		him[j] = 0.0;
	};
	fft(hre[..], him[..], false);
	for (let j = 0z; j < N; j += 1) {
		let m = (j: f64);
		if (j > N / 2) {
			m = (j: f64) - (N: f64);
		};
		let nr = 0.0;
		let ni = 0.0;
		if (math::absf64(m) <= 170.0) {
			nr = (kw[j] / 2.0) * him[j];
			ni = -(kw[j] / 2.0) * hre[j];
		};
		outre[j] = phre[j] * nr + phim[j] * ni;
		outim[j] = phre[j] * ni - phim[j] * nr;
	};
};

fn passo_rk4() void = {
	rhs(vre[..], vim[..], ezero_re[..], ezero_im[..],
		k1re[..], k1im[..]);
	for (let j = 0z; j < N; j += 1) {
		tre[j] = vre[j] + DT / 2.0 * k1re[j];
		tim[j] = vim[j] + DT / 2.0 * k1im[j];
	};
	rhs(tre[..], tim[..], ehalf_re[..], ehalf_im[..],
		k2re[..], k2im[..]);
	for (let j = 0z; j < N; j += 1) {
		tre[j] = vre[j] + DT / 2.0 * k2re[j];
		tim[j] = vim[j] + DT / 2.0 * k2im[j];
	};
	rhs(tre[..], tim[..], ehalf_re[..], ehalf_im[..],
		k3re[..], k3im[..]);
	for (let j = 0z; j < N; j += 1) {
		tre[j] = vre[j] + DT * k3re[j];
		tim[j] = vim[j] + DT * k3im[j];
	};
	rhs(tre[..], tim[..], efull_re[..], efull_im[..],
		k4re[..], k4im[..]);
	for (let j = 0z; j < N; j += 1) {
		vre[j] += DT / 6.0 *
			(k1re[j] + 2.0 * k2re[j] + 2.0 * k3re[j] + k4re[j]);
		vim[j] += DT / 6.0 *
			(k1im[j] + 2.0 * k2im[j] + 2.0 * k3im[j] + k4im[j]);
		const pr = phase_re[j] * efull_re[j] -
			phase_im[j] * efull_im[j];
		const pi = phase_re[j] * efull_im[j] +
			phase_im[j] * efull_re[j];
		phase_re[j] = pr;
		phase_im[j] = pi;
	};
};

// Invariantes do estado corrente; também preenche ucur.
fn invariantes_estado() invariantes = {
	for (let j = 0z; j < N; j += 1) {
		hre[j] = phase_re[j] * vre[j] - phase_im[j] * vim[j];
		him[j] = phase_re[j] * vim[j] + phase_im[j] * vre[j];
	};
	// u_x espectral: cópia em tre/tim
	for (let j = 0z; j < N; j += 1) {
		tre[j] = -kw[j] * him[j];
		tim[j] = kw[j] * hre[j];
	};
	fft(hre[..], him[..], true);
	fft(tre[..], tim[..], true);
	let m = 0.0;
	let p = 0.0;
	let h = 0.0;
	for (let j = 0z; j < N; j += 1) {
		ucur[j] = hre[j];
		const ux = tre[j];
		m += ucur[j];
		p += ucur[j] * ucur[j];
		h += ux * ux / 2.0 - ucur[j] * ucur[j] * ucur[j] / 6.0;
	};
	return invariantes { m = m * DX, p = p * DX, h = h * DX };
};

fn guardar_uhat(re: []f64, im: []f64) void = {
	for (let j = 0z; j < N; j += 1) {
		re[j] = phase_re[j] * vre[j] - phase_im[j] * vim[j];
		im[j] = phase_re[j] * vim[j] + phase_im[j] * vre[j];
	};
};

// Avaliação do interpolante espectral em x (busca de pico).
fn ueval(re: []f64, im: []f64, x: f64) f64 = {
	const y = x + L / 2.0;
	let s = 0.0;
	for (let j = 0z; j < N; j += 1) {
		const ang = kw[j] * y;
		s += re[j] * math::cosf64(ang) - im[j] * math::sinf64(ang);
	};
	return s / (N: f64);
};

type pico = struct {
	x: f64,
	a: f64,
};

fn buscar_pico(re: []f64, im: []f64, a: f64, b: f64) pico = {
	let lo = a;
	let hi = b;
	for (let i = 0z; i < 60z; i += 1) {
		const m1 = lo + (hi - lo) / 3.0;
		const m2 = hi - (hi - lo) / 3.0;
		if (ueval(re, im, m1) < ueval(re, im, m2)) {
			lo = m1;
		} else {
			hi = m2;
		};
	};
	const x = (lo + hi) / 2.0;
	return pico { x = x, a = ueval(re, im, x) };
};

type evol = struct {
	inv0: invariantes,
	inv1: invariantes,
	inv2: invariantes,
	rapido_ini: pico,
	lento_ini: pico,
	rapido_fim: pico,
	lento_fim: pico,
	max_meio: f64,
	x_max_meio: f64,
	erro_forma: f64,
};

let evol_cache: evol = evol {
	inv0 = invariantes { m = 0.0, p = 0.0, h = 0.0 },
	inv1 = invariantes { m = 0.0, p = 0.0, h = 0.0 },
	inv2 = invariantes { m = 0.0, p = 0.0, h = 0.0 },
	rapido_ini = pico { x = 0.0, a = 0.0 },
	lento_ini = pico { x = 0.0, a = 0.0 },
	rapido_fim = pico { x = 0.0, a = 0.0 },
	lento_fim = pico { x = 0.0, a = 0.0 },
	max_meio = 0.0,
	x_max_meio = 0.0,
	erro_forma = 0.0,
};
let evol_pronta: bool = false;

// Colisão: sóliton rápido A=12 (c=4) atrás, lento A=3 (c=1) à
// frente; t de 0 a 10, retrato do meio em t=5.334.
fn garantir_colisao() evol = {
	if (evol_pronta) {
		return evol_cache;
	};
	init_tabelas();
	for (let j = 0z; j < N; j += 1) {
		const x = -L / 2.0 + DX * (j: f64);
		vre[j] = soliton(12.0, x, -14.0) + soliton(3.0, x, 2.0);
		vim[j] = 0.0;
		phase_re[j] = 1.0;
		phase_im[j] = 0.0;
	};
	fft(vre[..], vim[..], false);
	guardar_uhat(uhat_ini_re[..], uhat_ini_im[..]);
	let r = evol_cache;
	r.inv0 = invariantes_estado();
	for (let j = 0z; j < N; j += 1) {
		snap0[j] = ucur[j];
	};
	r.rapido_ini = buscar_pico(uhat_ini_re[..], uhat_ini_im[..],
		-20.0, -8.0);
	r.lento_ini = buscar_pico(uhat_ini_re[..], uhat_ini_im[..],
		-4.0, 8.0);
	for (let passo = 1z; passo <= 5000z; passo += 1) {
		passo_rk4();
		if (passo == 2667z) {
			r.inv1 = invariantes_estado();
			for (let j = 0z; j < N; j += 1) {
				snap1[j] = ucur[j];
			};
			r.max_meio = ucur[0];
			r.x_max_meio = -L / 2.0;
			for (let j = 0z; j < N; j += 1) {
				if (ucur[j] > r.max_meio) {
					r.max_meio = ucur[j];
					r.x_max_meio = -L / 2.0 +
						DX * (j: f64);
				};
			};
		};
	};
	r.inv2 = invariantes_estado();
	for (let j = 0z; j < N; j += 1) {
		snap2[j] = ucur[j];
	};
	guardar_uhat(uhat_fim_re[..], uhat_fim_im[..]);
	r.lento_fim = buscar_pico(uhat_fim_re[..], uhat_fim_im[..],
		4.0, 16.0);
	r.rapido_fim = buscar_pico(uhat_fim_re[..], uhat_fim_im[..],
		21.0, 33.0);
	evol_cache = r;
	evol_pronta = true;
	return r;
};

// Sóliton único A=3 de x=−10, evoluído até t=5 (centro em −5).
fn evoluir_unico() evol = {
	init_tabelas();
	for (let j = 0z; j < N; j += 1) {
		const x = -L / 2.0 + DX * (j: f64);
		vre[j] = soliton(3.0, x, -10.0);
		vim[j] = 0.0;
		phase_re[j] = 1.0;
		phase_im[j] = 0.0;
	};
	fft(vre[..], vim[..], false);
	let r = evol_cache;
	r.inv0 = invariantes_estado();
	for (let passo = 1z; passo <= 2500z; passo += 1) {
		passo_rk4();
	};
	r.inv2 = invariantes_estado();
	guardar_uhat(uhat_fim_re[..], uhat_fim_im[..]);
	r.rapido_fim = buscar_pico(uhat_fim_re[..], uhat_fim_im[..],
		-9.0, -1.0);
	let erro = 0.0;
	for (let j = 0z; j < N; j += 1) {
		const x = -L / 2.0 + DX * (j: f64);
		const d = math::absf64(ucur[j] - soliton(3.0, x, -5.0));
		if (d > erro) {
			erro = d;
		};
	};
	r.erro_forma = erro;
	return r;
};

// ------------------------------------------------------------------
// Dispersão linear: u_t + u_xxx = 0, ω(k) = −k³.

type pacote = struct {
	max0: f64,
	max1: f64,
	rms0: f64,
	rms1: f64,
	centro1: f64,
	energia_ratio: f64,
};

fn dispersao_pacote() pacote = {
	init_tabelas();
	// pacote gaussiano σ=3, k0=1, evoluído exatamente até t=2
	for (let j = 0z; j < N; j += 1) {
		const x = -L / 2.0 + DX * (j: f64);
		hre[j] = math::expf64(-x * x / 18.0) * math::cosf64(x);
		him[j] = 0.0;
		ucur[j] = hre[j];
	};
	let max0 = 0.0;
	let soma0 = 0.0;
	let soma_x2_0 = 0.0;
	for (let j = 0z; j < N; j += 1) {
		const x = -L / 2.0 + DX * (j: f64);
		if (math::absf64(ucur[j]) > max0) {
			max0 = math::absf64(ucur[j]);
		};
		soma0 += ucur[j] * ucur[j];
		soma_x2_0 += x * x * ucur[j] * ucur[j];
	};
	fft(hre[..], him[..], false);
	for (let j = 0z; j < N; j += 1) {
		const c = math::cosf64(k3[j] * 2.0);
		const s = math::sinf64(k3[j] * 2.0);
		const re = hre[j] * c - him[j] * s;
		const im = hre[j] * s + him[j] * c;
		hre[j] = re;
		him[j] = im;
	};
	fft(hre[..], him[..], true);
	let max1 = 0.0;
	let soma1 = 0.0;
	let soma_x2_1 = 0.0;
	let soma_x_1 = 0.0;
	for (let j = 0z; j < N; j += 1) {
		const x = -L / 2.0 + DX * (j: f64);
		const u = hre[j];
		if (math::absf64(u) > max1) {
			max1 = math::absf64(u);
		};
		soma1 += u * u;
		soma_x2_1 += x * x * u * u;
		soma_x_1 += x * u * u;
	};
	return pacote {
		max0 = max0,
		max1 = max1,
		rms0 = math::sqrtf64(soma_x2_0 / soma0),
		rms1 = math::sqrtf64(soma_x2_1 / soma1),
		centro1 = soma_x_1 / soma1,
		energia_ratio = soma1 / soma0,
	};
};

// ------------------------------------------------------------------
// Gráfico SVG: os três retratos da colisão como gravura de canal —
// papel, tinta azul-marinho, quebra-mar de blocos e bóias.

fn pontos_perfil(snap: []f64) str = {
	// janela x em [−24, 36], u em [0, 13]; quadro 820×460
	let s = "";
	for (let j = 0z; j < N; j += 2) {
		const x = -L / 2.0 + DX * (j: f64);
		if (x < -24.0 || x > 36.0) {
			continue;
		};
		const px = 70.0 + (x + 24.0) / 60.0 * 680.0;
		let u = snap[j];
		if (u < 0.0) {
			u = 0.0;
		};
		const py = 360.0 - u / 13.0 * 260.0;
		s = strings::concat(s,
			fmt::asprintf("{:.1f},{:.1f} ", px, py)!)!;
	};
	return s;
};

fn grafico_svg() str = {
	const r = garantir_colisao();
	let s = "";
	s = strings::concat(s,
		"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"820\" ",
		"height=\"460\" viewBox=\"0 0 820 460\">\n",
		"<rect width=\"820\" height=\"460\" fill=\"#f2ede0\"/>\n",
		"<rect x=\"16\" y=\"16\" width=\"788\" height=\"428\" fill=\"none\" ",
		"stroke=\"#173a4d\" stroke-width=\"2\"/>\n",
		"<rect x=\"24\" y=\"24\" width=\"772\" height=\"412\" fill=\"none\" ",
		"stroke=\"#8a7f63\" stroke-width=\"1\"/>\n",
		"<text x=\"410\" y=\"56\" text-anchor=\"middle\" ",
		"font-family=\"Georgia,serif\" font-size=\"25\" ",
		"fill=\"#173a4d\">A colisão de dois sólitons</text>\n",
		"<text x=\"410\" y=\"80\" text-anchor=\"middle\" ",
		"font-family=\"Georgia,serif\" font-size=\"14\" ",
		"fill=\"#4a4a44\">canal de navegação · A=12 (c=4) alcança ",
		"A=3 (c=1), atravessa e sai inteiro</text>\n")!;
	// hachuras da água (gravura)
	for (let i = 0z; i < 3z; i += 1) {
		const y = 388.0 + (i: f64) * 5.0;
		s = strings::concat(s, fmt::asprintf(
			"<line x1=\"70\" y1=\"{:.0f}\" x2=\"750\" y2=\"{:.0f}\" stroke=\"#2e6b62\" stroke-width=\"1\" stroke-dasharray=\"14 10\"/>\n",
			y, y)!)!;
	};
	// eixo e marcas
	s = strings::concat(s,
		"<line x1=\"70\" y1=\"360\" x2=\"750\" y2=\"360\" ",
		"stroke=\"#173a4d\" stroke-width=\"2\"/>\n")!;
	for (let i = 0z; i <= 6z; i += 1) {
		const x = -24.0 + (i: f64) * 10.0;
		const px = 70.0 + (x + 24.0) / 60.0 * 680.0;
		s = strings::concat(s, fmt::asprintf(
			"<line x1=\"{:.1f}\" y1=\"360\" x2=\"{:.1f}\" y2=\"368\" stroke=\"#173a4d\" stroke-width=\"1\"/><text x=\"{:.1f}\" y=\"382\" text-anchor=\"middle\" font-family=\"Georgia,serif\" font-size=\"12\" fill=\"#4a4a44\">{:.0f}</text>\n",
			px, px, px, x)!)!;
	};
	// quebra-mar de blocos de pedra à esquerda
	for (let linha = 0z; linha < 3z; linha += 1) {
		for (let bloco = 0z; bloco < 4z; bloco += 1) {
			const bx = 34.0 + (bloco: f64) * 22.0 +
				(linha: f64) * 6.0;
			const by = 360.0 - ((linha: f64) + 1.0) * 16.0;
			s = strings::concat(s, fmt::asprintf(
				"<rect x=\"{:.0f}\" y=\"{:.0f}\" width=\"20\" height=\"14\" fill=\"#6b6a60\" stroke=\"#3d3c35\" stroke-width=\"1\"/>\n",
				bx, by)!)!;
		};
	};
	s = strings::concat(s,
		"<text x=\"76\" y=\"302\" font-family=\"Georgia,serif\" ",
		"font-size=\"12\" fill=\"#3d3c35\">quebra-mar</text>\n")!;
	// bóias do canal
	for (let i = 0z; i < 3z; i += 1) {
		const bx = 250.0 + (i: f64) * 200.0;
		s = strings::concat(s, fmt::asprintf(
			"<polygon points=\"{:.0f},344 {:.0f},360 {:.0f},360\" fill=\"#a63d2f\"/><line x1=\"{:.0f}\" y1=\"344\" x2=\"{:.0f}\" y2=\"332\" stroke=\"#a63d2f\" stroke-width=\"2\"/>\n",
			bx, bx - 8.0, bx + 8.0, bx, bx)!)!;
	};
	// os três perfis
	s = strings::concat(s, fmt::asprintf(
		"<polyline points=\"{}\" fill=\"none\" stroke=\"#8a7f63\" stroke-width=\"2\"/>\n",
		pontos_perfil(snap0[..]))!)!;
	s = strings::concat(s, fmt::asprintf(
		"<polyline points=\"{}\" fill=\"none\" stroke=\"#a63d2f\" stroke-width=\"2\" stroke-dasharray=\"6 4\"/>\n",
		pontos_perfil(snap1[..]))!)!;
	s = strings::concat(s, fmt::asprintf(
		"<polyline points=\"{}\" fill=\"none\" stroke=\"#173a4d\" stroke-width=\"2.5\"/>\n",
		pontos_perfil(snap2[..]))!)!;
	// legenda com valores reais
	s = strings::concat(s, fmt::asprintf(
		"<text x=\"70\" y=\"414\" font-family=\"Georgia,serif\" font-size=\"13\" fill=\"#8a7f63\">— t = 0: picos {:.2f} e {:.2f}</text>\n",
		r.rapido_ini.a, r.lento_ini.a)!)!;
	s = strings::concat(s, fmt::asprintf(
		"<text x=\"330\" y=\"414\" font-family=\"Georgia,serif\" font-size=\"13\" fill=\"#a63d2f\">- - t = 5.334: cristas em fusão, máx {:.2f}</text>\n",
		r.max_meio)!)!;
	s = strings::concat(s, fmt::asprintf(
		"<text x=\"70\" y=\"430\" font-family=\"Georgia,serif\" font-size=\"13\" fill=\"#173a4d\">— t = 10: picos {:.2f} e {:.2f}, amplitudes recuperadas; só a fase muda (ln 3)</text>\n",
		r.rapido_fim.a, r.lento_fim.a)!)!;
	s = strings::concat(s, "</svg>\n")!;
	return s;
};

// ------------------------------------------------------------------
// Página HTML (mesma identidade: canal, quebra-mar, gravura).

fn pagina_html() str = {
	const r = garantir_colisao();
	const pac = dispersao_pacote();
	let s = "";
	s = strings::concat(s,
		"<!DOCTYPE html>\n<html lang=\"pt-BR\">\n<head>\n",
		"<meta charset=\"utf-8\">\n",
		"<title>ARA 393 — Sólitons em Hare</title>\n",
		"<style>\n",
		"body{background:#f2ede0;color:#22251f;font-family:Georgia,serif;",
		"margin:0;padding:32px 16px}\n",
		"main{max-width:860px;margin:0 auto;border:2px solid #173a4d;",
		"outline:1px solid #8a7f63;outline-offset:6px;padding:36px 44px;",
		"background:#f7f3e8}\n",
		"h1{color:#173a4d;text-align:center;margin:4px 0;font-size:40px}\n",
		".slogan{text-align:center;font-style:italic;color:#2e6b62;",
		"font-size:19px;margin:6px 0 18px}\n",
		".canal{text-align:center;letter-spacing:4px;color:#a63d2f;",
		"font-size:13px}\n",
		"h2{color:#173a4d;border-bottom:1px solid #8a7f63;",
		"padding-bottom:4px;margin-top:30px}\n",
		"table{border-collapse:collapse;margin:12px auto}\n",
		"td,th{border:1px solid #8a7f63;padding:6px 14px;",
		"text-align:right;font-family:ui-monospace,monospace;",
		"font-size:14px}\n",
		"th{background:#e7dfca;text-align:center}\n",
		"p{line-height:1.55}\n",
		".nota{color:#4a4a44;font-size:14px}\n",
		"svg{max-width:100%;height:auto;display:block;margin:0 auto}\n",
		"</style>\n</head>\n<body>\n<main>\n",
		"<p class=\"canal\">CANAL DE NAVEGAÇÃO · QUEBRA-MAR 393</p>\n",
		"<h1>ARA 393 — Sólitons</h1>\n",
		"<p class=\"slogan\">A onda que não se desfaz</p>\n",
		"<p>Na equação de Korteweg–de Vries ",
		"<b>u<sub>t</sub> + u·u<sub>x</sub> + u<sub>xxx</sub> = 0</b> ",
		"(convenção declarada deste agente), a onda solitária ",
		"u = A·sech²(k(x − c·t)), com k = √(A/12) e <b>c = A/3</b>, ",
		"viaja sem mudar de forma: a não-linearidade empina a crista ",
		"na mesma medida em que a dispersão a espalha.</p>\n")!;
	s = strings::concat(s, grafico_svg())!;
	s = strings::concat(s, fmt::asprintf(
		"<h2>A colisão, em números</h2>\n<p>O sóliton rápido (A=12, c=4) parte de x={:.3f}, alcança o lento (A=3, c=1) em x={:.3f}, as cristas se fundem com máximo {:.4f} em t=5.334 e os dois saem inteiros: amplitudes {:.4f} e {:.4f} em t=10. O único rastro da colisão é o deslocamento de fase: {:+.4f} para o rápido (teoria: ln 3 = 1.0986) e {:+.4f} para o lento (teoria: −2·ln 3 = −2.1972).</p>\n",
		r.rapido_ini.x, r.lento_ini.x, r.max_meio,
		r.rapido_fim.a, r.lento_fim.a,
		r.rapido_fim.x - 26.0, r.lento_fim.x - 12.0)!)!;
	s = strings::concat(s,
		"<h2>Invariantes</h2>\n<table>\n",
		"<tr><th></th><th>massa M=∫u</th><th>momento P=∫u²</th>",
		"<th>energia H=∫(u<sub>x</sub>²/2−u³/6)</th></tr>\n")!;
	s = strings::concat(s, fmt::asprintf(
		"<tr><td>A=3</td><td>{:.4f}</td><td>{:.4f}</td><td>{:.4f}</td></tr>\n",
		massa(3.0), momento(3.0), energia(3.0))!)!;
	s = strings::concat(s, fmt::asprintf(
		"<tr><td>A=12</td><td>{:.4f}</td><td>{:.4f}</td><td>{:.4f}</td></tr>\n",
		massa(12.0), momento(12.0), energia(12.0))!)!;
	s = strings::concat(s, fmt::asprintf(
		"<tr><td>colisão t=0</td><td>{:.4f}</td><td>{:.4f}</td><td>{:.4f}</td></tr>\n",
		r.inv0.m, r.inv0.p, r.inv0.h)!)!;
	s = strings::concat(s, fmt::asprintf(
		"<tr><td>colisão t=10</td><td>{:.4f}</td><td>{:.4f}</td><td>{:.4f}</td></tr>\n",
		r.inv2.m, r.inv2.p, r.inv2.h)!)!;
	s = strings::concat(s, "</table>\n")!;
	s = strings::concat(s, fmt::asprintf(
		"<h2>E sem não-linearidade?</h2>\n<p>Na equação linear u<sub>t</sub> + u<sub>xxx</sub> = 0, ω(k) = −k³ e cada componente viaja à sua velocidade: um pacote gaussiano (σ=3, k<sub>0</sub>=1) cai de máximo {:.4f} para {:.4f} em t=2 e a largura RMS cresce de {:.4f} para {:.4f}. É a dispersão que o sóliton doma.</p>\n",
		pac.max0, pac.max1, pac.rms0, pac.rms1)!)!;
	s = strings::concat(s,
		"<p class=\"nota\">Núcleo em Hare: FFT própria e evolução ",
		"pseudo-espectral IFRK4 (N=512, dt=0.002, regra dos 2/3). ",
		"API em /api/resumo, /api/onda?a=12, /api/colisao, ",
		"/api/invariantes e /api/dispersao.</p>\n",
		"</main>\n</body>\n</html>\n")!;
	return s;
};

// ------------------------------------------------------------------
// API JSON.

fn api_json(rota: str, a: f64) str = {
	if (rota == "resumo") {
		return fmt::asprintf(
			"{{\"agente\":\"ARA 393\",\"tema\":\"sólitons (KdV)\",\"linguagem\":\"Hare\",\"equacao\":\"u_t + u*u_x + u_xxx = 0\",\"convencao\":\"c = A/3, k = sqrt(A/12)\",\"onda_a3\":{{\"amplitude\":3.0,\"k\":{:.6f},\"c\":{:.6f},\"massa\":{:.6f},\"momento\":{:.6f},\"energia\":{:.6f}}},\"onda_a12\":{{\"amplitude\":12.0,\"k\":{:.6f},\"c\":{:.6f},\"massa\":{:.6f},\"momento\":{:.6f},\"energia\":{:.6f}}}}}\n",
			kappa(3.0), velocidade(3.0), massa(3.0),
			momento(3.0), energia(3.0),
			kappa(12.0), velocidade(12.0), massa(12.0),
			momento(12.0), energia(12.0))!;
	} else if (rota == "onda") {
		const q = invariantes_quadratura(a);
		return fmt::asprintf(
			"{{\"amplitude\":{:.6f},\"k\":{:.6f},\"c\":{:.6f},\"largura_fwhm\":{:.6f},\"massa\":{:.6f},\"momento\":{:.6f},\"energia\":{:.6f},\"massa_numerica\":{:.6f},\"momento_numerico\":{:.6f},\"energia_numerica\":{:.6f}}}\n",
			a, kappa(a), velocidade(a), largura_fwhm(a),
			massa(a), momento(a), energia(a), q.m, q.p, q.h)!;
	} else if (rota == "colisao") {
		const r = garantir_colisao();
		return fmt::asprintf(
			"{{\"rapido\":{{\"amplitude_ini\":{:.6f},\"x_ini\":{:.6f},\"amplitude_fim\":{:.6f},\"x_fim\":{:.6f},\"fase\":{:.6f},\"fase_teoria\":{:.6f}}},\"lento\":{{\"amplitude_ini\":{:.6f},\"x_ini\":{:.6f},\"amplitude_fim\":{:.6f},\"x_fim\":{:.6f},\"fase\":{:.6f},\"fase_teoria\":{:.6f}}},\"max_meio\":{:.6f},\"x_max_meio\":{:.6f},\"massa_ini\":{:.6f},\"massa_fim\":{:.6f},\"momento_ini\":{:.6f},\"momento_fim\":{:.6f},\"energia_ini\":{:.6f},\"energia_fim\":{:.6f}}}\n",
			r.rapido_ini.a, r.rapido_ini.x,
			r.rapido_fim.a, r.rapido_fim.x,
			r.rapido_fim.x - 26.0, math::logf64(3.0),
			r.lento_ini.a, r.lento_ini.x,
			r.lento_fim.a, r.lento_fim.x,
			r.lento_fim.x - 12.0, -2.0 * math::logf64(3.0),
			r.max_meio, r.x_max_meio,
			r.inv0.m, r.inv2.m, r.inv0.p, r.inv2.p,
			r.inv0.h, r.inv2.h)!;
	} else if (rota == "invariantes") {
		const r = garantir_colisao();
		return fmt::asprintf(
			"{{\"a3\":{{\"massa\":{:.6f},\"momento\":{:.6f},\"energia\":{:.6f}}},\"a12\":{{\"massa\":{:.6f},\"momento\":{:.6f},\"energia\":{:.6f}}},\"colisao_t0\":{{\"massa\":{:.6f},\"momento\":{:.6f},\"energia\":{:.6f}}},\"colisao_t10\":{{\"massa\":{:.6f},\"momento\":{:.6f},\"energia\":{:.6f}}}}}\n",
			massa(3.0), momento(3.0), energia(3.0),
			massa(12.0), momento(12.0), energia(12.0),
			r.inv0.m, r.inv0.p, r.inv0.h,
			r.inv2.m, r.inv2.p, r.inv2.h)!;
	} else if (rota == "dispersao") {
		const pac = dispersao_pacote();
		return fmt::asprintf(
			"{{\"relacao\":\"omega(k) = -k^3\",\"k1\":{{\"omega\":-1.0,\"v_fase\":-1.0,\"v_grupo\":-3.0}},\"pacote\":{{\"sigma\":3.0,\"k0\":1.0,\"t\":2.0,\"max_ini\":{:.6f},\"max_fim\":{:.6f},\"rms_ini\":{:.6f},\"rms_fim\":{:.6f},\"centro_fim\":{:.6f},\"energia_ratio\":{:.6f}}}}}\n",
			pac.max0, pac.max1, pac.rms0, pac.rms1,
			pac.centro1, pac.energia_ratio)!;
	};
	return "{\"erro\":\"rota desconhecida\"}\n";
};

// ------------------------------------------------------------------
// Comandos.

fn cmd_onda(a: f64) void = {
	fmt::printfln("Onda solitária da KdV: u = A·sech²(k(x − c·t))")!;
	fmt::printfln("Convenção: u_t + u·u_x + u_xxx = 0, k = √(A/12), c = A/3")!;
	fmt::printfln("A = {:.6f}", a)!;
	fmt::printfln("k = {:.6f}   c = {:.6f}   largura (FWHM) = {:.6f}",
		kappa(a), velocidade(a), largura_fwhm(a))!;
	fmt::printfln("Perfil: u(0) = {:.6f}, u(1) = {:.6f}, u(2) = {:.6f}, u(4) = {:.6f}",
		soliton(a, 0.0, 0.0), soliton(a, 1.0, 0.0),
		soliton(a, 2.0, 0.0), soliton(a, 4.0, 0.0))!;
	const q = invariantes_quadratura(a);
	fmt::printfln("Massa   M = ∫u dx = {:.6f} (quadratura {:.6f})",
		massa(a), q.m)!;
	fmt::printfln("Momento P = ∫u² dx = {:.6f} (quadratura {:.6f})",
		momento(a), q.p)!;
	fmt::printfln("Energia H = ∫(u_x²/2 − u³/6) dx = {:.6f} (quadratura {:.6f})",
		energia(a), q.h)!;
	fmt::printfln("Mais alta é mais rápida e mais estreita: c = A/3.")!;
};

fn cmd_colisao() void = {
	const r = garantir_colisao();
	fmt::printfln("Colisão elástica de dois sólitons (IFRK4 espectral, N=512, dt=0.002)")!;
	fmt::printfln("t = 0.000: rápido A = {:.6f} em x = {:.6f}; lento A = {:.6f} em x = {:.6f}",
		r.rapido_ini.a, r.rapido_ini.x, r.lento_ini.a,
		r.lento_ini.x)!;
	fmt::printfln("t = 5.334: cristas em fusão, máximo = {:.6f} em x = {:.6f}",
		r.max_meio, r.x_max_meio)!;
	fmt::printfln("t = 10.000: rápido A = {:.6f} em x = {:.6f}; lento A = {:.6f} em x = {:.6f}",
		r.rapido_fim.a, r.rapido_fim.x, r.lento_fim.a,
		r.lento_fim.x)!;
	fmt::printfln("Amplitudes recuperadas: 12 -> {:.6f}, 3 -> {:.6f}",
		r.rapido_fim.a, r.lento_fim.a)!;
	fmt::printfln("Deslocamento de fase do rápido: {:+.6f} (teoria ln 3 = {:.6f})",
		r.rapido_fim.x - 26.0, math::logf64(3.0))!;
	fmt::printfln("Deslocamento de fase do lento: {:+.6f} (teoria −2·ln 3 = {:.6f})",
		r.lento_fim.x - 12.0, -2.0 * math::logf64(3.0))!;
	fmt::printfln("Massa {:.6f} -> {:.6f}; momento {:.6f} -> {:.6f}; energia {:.6f} -> {:.6f}",
		r.inv0.m, r.inv2.m, r.inv0.p, r.inv2.p, r.inv0.h, r.inv2.h)!;
	fmt::printfln("Os sólitons atravessam um ao outro e saem inteiros: só a fase muda.")!;
};

fn cmd_invariantes() void = {
	fmt::printfln("Invariantes da KdV: M = ∫u dx, P = ∫u² dx, H = ∫(u_x²/2 − u³/6) dx")!;
	const amps: [3]f64 = [0.75, 3.0, 12.0];
	for (let i = 0z; i < 3z; i += 1) {
		const a = amps[i];
		const q = invariantes_quadratura(a);
		fmt::printfln("A = {:.2f}: M = {:.6f} ({:.6f}), P = {:.6f} ({:.6f}), H = {:.6f} ({:.6f})",
			a, massa(a), q.m, momento(a), q.p, energia(a), q.h)!;
	};
	fmt::printfln("(entre parênteses: quadratura trapezoidal do perfil)")!;
	const r = garantir_colisao();
	fmt::printfln("Na colisão (evolução numérica):")!;
	fmt::printfln("t = 0.000:  M = {:.6f}, P = {:.6f}, H = {:.6f}",
		r.inv0.m, r.inv0.p, r.inv0.h)!;
	fmt::printfln("t = 5.334:  M = {:.6f}, P = {:.6f}, H = {:.6f}",
		r.inv1.m, r.inv1.p, r.inv1.h)!;
	fmt::printfln("t = 10.000: M = {:.6f}, P = {:.6f}, H = {:.6f}",
		r.inv2.m, r.inv2.p, r.inv2.h)!;
	fmt::printfln("Soma analítica dos dois: M = {:.6f}, P = {:.6f}, H = {:.6f}",
		massa(12.0) + massa(3.0), momento(12.0) + momento(3.0),
		energia(12.0) + energia(3.0))!;
};

fn cmd_dispersao() void = {
	fmt::printfln("Dispersão linear: u_t + u_xxx = 0, ω(k) = −k³")!;
	fmt::printfln("v_fase = ω/k = −k², v_grupo = dω/dk = −3k²")!;
	const ks: [4]f64 = [0.5, 1.0, 1.5, 2.0];
	for (let i = 0z; i < 4z; i += 1) {
		const k = ks[i];
		fmt::printfln("k = {:.2f}: ω = {:.6f}, v_fase = {:.6f}, v_grupo = {:.6f}",
			k, -k * k * k, -k * k, -3.0 * k * k)!;
	};
	const pac = dispersao_pacote();
	fmt::printfln("Pacote gaussiano σ = 3, k0 = 1, sem não-linearidade:")!;
	fmt::printfln("t = 0: máximo = {:.6f}, largura RMS = {:.6f}",
		pac.max0, pac.rms0)!;
	fmt::printfln("t = 2: máximo = {:.6f}, largura RMS = {:.6f}, centro = {:.6f}",
		pac.max1, pac.rms1, pac.centro1)!;
	fmt::printfln("Energia ∫u² conservada (razão {:.6f}), mas a forma se desfaz.", pac.energia_ratio)!;
	fmt::printfln("O sóliton é o equilíbrio: u·u_x empina, u_xxx espalha, a forma fica.")!;
};

fn cmd_demo() void = {
	fmt::printfln("ARA 393 — Sólitons em Hare")!;
	fmt::printfln("A onda que não se desfaz")!;
	fmt::printfln("Equação de Korteweg–de Vries: u_t + u·u_x + u_xxx = 0")!;
	fmt::printfln("")!;
	fmt::printfln("[1] Onda solitária u = A·sech²(k(x − c·t)), k = √(A/12), c = A/3")!;
	fmt::printfln("A = 3.00:  k = {:.6f}, c = {:.6f}, largura (FWHM) = {:.6f}",
		kappa(3.0), velocidade(3.0), largura_fwhm(3.0))!;
	fmt::printfln("A = 12.00: k = {:.6f}, c = {:.6f}, largura (FWHM) = {:.6f}",
		kappa(12.0), velocidade(12.0), largura_fwhm(12.0))!;
	fmt::printfln("Mais alta é mais rápida e mais estreita.")!;
	fmt::printfln("Perfil A=3: u(0) = {:.6f}, u(1) = {:.6f}, u(2) = {:.6f}, u(4) = {:.6f}",
		soliton(3.0, 0.0, 0.0), soliton(3.0, 1.0, 0.0),
		soliton(3.0, 2.0, 0.0), soliton(3.0, 4.0, 0.0))!;
	fmt::printfln("")!;
	fmt::printfln("[2] Invariantes M = ∫u, P = ∫u², H = ∫(u_x²/2 − u³/6)")!;
	fmt::printfln("A = 3:  M = {:.6f}, P = {:.6f}, H = {:.6f}",
		massa(3.0), momento(3.0), energia(3.0))!;
	fmt::printfln("A = 12: M = {:.6f}, P = {:.6f}, H = {:.6f}",
		massa(12.0), momento(12.0), energia(12.0))!;
	fmt::printfln("")!;
	fmt::printfln("[3] Colisão elástica (evolução espectral IFRK4, N=512, dt=0.002)")!;
	const r = garantir_colisao();
	fmt::printfln("t = 0.000: rápido A = {:.6f} em x = {:.6f}; lento A = {:.6f} em x = {:.6f}",
		r.rapido_ini.a, r.rapido_ini.x, r.lento_ini.a,
		r.lento_ini.x)!;
	fmt::printfln("t = 5.334: cristas em fusão, máximo = {:.6f} em x = {:.6f}",
		r.max_meio, r.x_max_meio)!;
	fmt::printfln("t = 10.000: rápido A = {:.6f} em x = {:.6f}; lento A = {:.6f} em x = {:.6f}",
		r.rapido_fim.a, r.rapido_fim.x, r.lento_fim.a,
		r.lento_fim.x)!;
	fmt::printfln("Amplitudes recuperadas: 12 -> {:.6f}, 3 -> {:.6f}",
		r.rapido_fim.a, r.lento_fim.a)!;
	fmt::printfln("Fase do rápido: {:+.6f} (teoria ln 3 = {:.6f})",
		r.rapido_fim.x - 26.0, math::logf64(3.0))!;
	fmt::printfln("Fase do lento: {:+.6f} (teoria −2·ln 3 = {:.6f})",
		r.lento_fim.x - 12.0, -2.0 * math::logf64(3.0))!;
	fmt::printfln("Massa {:.6f} -> {:.6f}; momento {:.6f} -> {:.6f}; energia {:.6f} -> {:.6f}",
		r.inv0.m, r.inv2.m, r.inv0.p, r.inv2.p, r.inv0.h, r.inv2.h)!;
	fmt::printfln("")!;
	fmt::printfln("[4] Dispersão linear ω(k) = −k³ (sem o termo u·u_x)")!;
	fmt::printfln("k = 1.00: ω = -1.000000, v_fase = -1.000000, v_grupo = -3.000000")!;
	const pac = dispersao_pacote();
	fmt::printfln("Pacote σ=3, k0=1: máximo {:.6f} -> {:.6f} em t=2",
		pac.max0, pac.max1)!;
	fmt::printfln("Largura RMS {:.6f} -> {:.6f}: sem não-linearidade, a onda se desfaz.",
		pac.rms0, pac.rms1)!;
	fmt::printfln("Com ela, nasce o sóliton: a onda que não se desfaz.")!;
};

fn cmd_ajuda() void = {
	fmt::printfln("ARA 393 — Sólitons em Hare (KdV: u_t + u·u_x + u_xxx = 0)")!;
	fmt::printfln("Uso: ara393 <comando> [argumento]")!;
	fmt::printfln("  --version      ARA 393 1.0.0")!;
	fmt::printfln("  demo           demonstração determinística completa")!;
	fmt::printfln("  onda [A]       onda solitária de amplitude A (padrão 3)")!;
	fmt::printfln("  colisao        colisão elástica de dois sólitons")!;
	fmt::printfln("  invariantes    massa, momento e energia")!;
	fmt::printfln("  dispersao      dispersão linear e pacote gaussiano")!;
	fmt::printfln("  grafico        SVG dos três retratos da colisão (stdout)")!;
	fmt::printfln("  pagina         página HTML do canal (stdout)")!;
	fmt::printfln("  api <rota> [A] JSON: resumo, onda, colisao, invariantes, dispersao")!;
	fmt::printfln("  testes         verificações internas em Hare")!;
	fmt::printfln("  ajuda          esta ajuda")!;
};

// ------------------------------------------------------------------
// Testes internos.

let testes_total: int = 0;
let testes_falhas: int = 0;

fn conferir(cond: bool, nome: str) void = {
	testes_total += 1;
	if (!cond) {
		testes_falhas += 1;
		fmt::printfln("FALHOU: {}", nome)!;
	};
};

fn perto(a: f64, b: f64, tol: f64) bool =
	math::absf64(a - b) <= tol;

fn cmd_testes() void = {
	init_tabelas();
	// relação amplitude–velocidade–largura (c = A/3)
	conferir(perto(kappa(3.0), 0.5, 1e-12), "k(A=3)=1/2");
	conferir(perto(kappa(12.0), 1.0, 1e-12), "k(A=12)=1");
	conferir(perto(kappa(0.75), 0.25, 1e-12), "k(A=0.75)=1/4");
	conferir(perto(kappa(27.0), 1.5, 1e-12), "k(A=27)=3/2");
	conferir(perto(velocidade(3.0), 1.0, 1e-12), "c(A=3)=1");
	conferir(perto(velocidade(12.0), 4.0, 1e-12), "c(A=12)=4");
	conferir(perto(velocidade(0.75), 0.25, 1e-12), "c(A=0.75)=1/4");
	conferir(perto(velocidade(27.0), 9.0, 1e-12), "c(A=27)=9");
	// invariantes analíticos
	conferir(perto(massa(3.0), 12.0, 1e-9), "M(A=3)=12");
	conferir(perto(momento(3.0), 24.0, 1e-9), "P(A=3)=24");
	conferir(perto(energia(3.0), -7.2, 1e-9), "H(A=3)=-7.2");
	conferir(perto(massa(12.0), 24.0, 1e-9), "M(A=12)=24");
	conferir(perto(momento(12.0), 192.0, 1e-9), "P(A=12)=192");
	conferir(perto(energia(12.0), -230.4, 1e-9), "H(A=12)=-230.4");
	conferir(perto(massa(0.75), 6.0, 1e-9), "M(A=0.75)=6");
	conferir(perto(momento(0.75), 3.0, 1e-9), "P(A=0.75)=3");
	conferir(perto(energia(0.75), -0.225, 1e-9), "H(A=0.75)=-0.225");
	conferir(perto(massa(27.0), 36.0, 1e-9), "M(A=27)=36");
	conferir(perto(momento(27.0), 648.0, 1e-9), "P(A=27)=648");
	conferir(perto(energia(27.0), -1749.6, 1e-9), "H(A=27)=-1749.6");
	// perfil sech²
	conferir(perto(soliton(3.0, 0.0, 0.0), 3.0, 1e-12), "u(0)=A");
	conferir(perto(soliton(3.0, 1.0, 0.0), 2.359343, 1e-6),
		"u(1) A=3");
	conferir(perto(soliton(3.0, 2.0, 0.0), 1.259923, 1e-6),
		"u(2) A=3");
	conferir(perto(soliton(3.0, 4.0, 0.0), 0.211952, 1e-6),
		"u(4) A=3");
	conferir(perto(soliton(3.0, 6.0, 0.0), 0.029598, 1e-6),
		"u(6) A=3");
	conferir(perto(soliton(12.0, 1.0, 0.0),
		12.0 * 0.419974, 1e-5), "u(1) A=12 = 12 sech²(1)");
	conferir(perto(soliton(3.0, -2.0, 0.0),
		soliton(3.0, 2.0, 0.0), 1e-12), "simetria do perfil");
	conferir(soliton(3.0, 1.0, 0.0) > soliton(3.0, 2.0, 0.0) &&
		soliton(3.0, 2.0, 0.0) > soliton(3.0, 3.0, 0.0),
		"decaimento monotônico");
	conferir(perto(largura_fwhm(3.0), 3.525494, 1e-6),
		"FWHM A=3");
	conferir(perto(largura_fwhm(12.0), 1.762747, 1e-6),
		"FWHM A=12");
	conferir(perto(soliton(3.0, largura_fwhm(3.0) / 2.0, 0.0),
		1.5, 1e-9), "u(FWHM/2)=A/2");
	// equação da onda viajante: −cU + U²/2 + U'' = 0,
	// U'' = 4k²U − 6k²U²/A
	const amps: [2]f64 = [3.0, 12.0];
	for (let i = 0z; i < 2z; i += 1) {
		const a = amps[i];
		const k = kappa(a);
		const xs: [3]f64 = [0.0, 0.7, 2.3];
		for (let j = 0z; j < 3z; j += 1) {
			const u = soliton(a, xs[j], 0.0);
			const upp = 4.0 * k * k * u -
				6.0 * k * k * u * u / a;
			conferir(perto(-velocidade(a) * u + u * u / 2.0 +
				upp, 0.0, 1e-9), "onda viajante satisfaz a EDO");
		};
	};
	// quadratura contra analítico
	const q3 = invariantes_quadratura(3.0);
	conferir(perto(q3.m, 12.0, 1e-6), "quadratura M A=3");
	conferir(perto(q3.p, 24.0, 1e-6), "quadratura P A=3");
	conferir(perto(q3.h, -7.2, 1e-6), "quadratura H A=3");
	const q12 = invariantes_quadratura(12.0);
	conferir(perto(q12.m, 24.0, 1e-6), "quadratura M A=12");
	conferir(perto(q12.p, 192.0, 1e-5), "quadratura P A=12");
	conferir(perto(q12.h, -230.4, 1e-5), "quadratura H A=12");
	// FFT: ida e volta, Parseval, derivada de cosseno
	for (let j = 0z; j < N; j += 1) {
		const x = -L / 2.0 + DX * (j: f64);
		hre[j] = soliton(3.0, x, 0.0);
		him[j] = 0.0;
		ucur[j] = hre[j];
	};
	fft(hre[..], him[..], false);
	let soma_freq = 0.0;
	for (let j = 0z; j < N; j += 1) {
		soma_freq += hre[j] * hre[j] + him[j] * him[j];
	};
	let soma_tempo = 0.0;
	for (let j = 0z; j < N; j += 1) {
		soma_tempo += ucur[j] * ucur[j];
	};
	conferir(perto(soma_freq / (N: f64), soma_tempo, 1e-6),
		"Parseval");
	fft(hre[..], him[..], true);
	let erro_fft = 0.0;
	for (let j = 0z; j < N; j += 1) {
		const d = math::absf64(hre[j] - ucur[j]);
		if (d > erro_fft) {
			erro_fft = d;
		};
	};
	conferir(erro_fft < 1e-10, "FFT ida e volta");
	// derivada espectral de cos(2π·3·y/L)
	for (let j = 0z; j < N; j += 1) {
		const y = DX * (j: f64);
		hre[j] = math::cosf64(2.0 * math::PI * 3.0 * y / L);
		him[j] = 0.0;
	};
	fft(hre[..], him[..], false);
	for (let j = 0z; j < N; j += 1) {
		const re = -kw[j] * him[j];
		const im = kw[j] * hre[j];
		hre[j] = re;
		him[j] = im;
	};
	fft(hre[..], him[..], true);
	let erro_deriv = 0.0;
	for (let j = 0z; j < N; j += 1) {
		const y = DX * (j: f64);
		const esperado = -(2.0 * math::PI * 3.0 / L) *
			math::sinf64(2.0 * math::PI * 3.0 * y / L);
		const d = math::absf64(hre[j] - esperado);
		if (d > erro_deriv) {
			erro_deriv = d;
		};
	};
	conferir(erro_deriv < 1e-10, "derivada espectral");
	// sóliton único evoluído: forma, posição, invariantes
	const uni = evoluir_unico();
	conferir(perto(uni.rapido_fim.a, 3.0, 0.01),
		"único: amplitude final 3");
	conferir(perto(uni.rapido_fim.x, -5.0, 0.01),
		"único: centro em −5 após t=5 (c=1)");
	conferir(uni.erro_forma < 0.01, "único: erro de forma pequeno");
	conferir(perto(uni.inv2.m, 12.0, 0.01), "único: massa 12");
	conferir(perto(uni.inv2.p, 24.0, 0.01), "único: momento 24");
	conferir(perto(uni.inv2.h, -7.2, 0.01), "único: energia −7.2");
	// colisão
	const r = garantir_colisao();
	conferir(perto(r.rapido_ini.a, 12.0, 0.01), "colisão: A rápido inicial");
	conferir(perto(r.lento_ini.a, 3.0, 0.01), "colisão: A lento inicial");
	conferir(perto(r.rapido_ini.x, -14.0, 0.01), "colisão: x rápido inicial");
	conferir(perto(r.lento_ini.x, 2.0, 0.01), "colisão: x lento inicial");
	conferir(perto(r.rapido_fim.a, 12.0, 0.05),
		"colisão: amplitude rápida recuperada");
	conferir(perto(r.lento_fim.a, 3.0, 0.05),
		"colisão: amplitude lenta recuperada");
	conferir(perto(r.rapido_fim.x - 26.0, math::logf64(3.0), 0.03),
		"colisão: fase do rápido = ln 3");
	conferir(perto(r.lento_fim.x - 12.0, -2.0 * math::logf64(3.0),
		0.03), "colisão: fase do lento = −2 ln 3");
	conferir(r.max_meio > 8.0 && r.max_meio < 12.0,
		"colisão: máximo fundido entre 8 e 12");
	conferir(perto(r.inv0.m, 36.0, 0.01), "colisão: massa inicial 36");
	conferir(perto(r.inv2.m, r.inv0.m, 0.01),
		"colisão: massa conservada");
	conferir(perto(r.inv2.p, r.inv0.p, 0.05),
		"colisão: momento conservado");
	conferir(perto(r.inv2.h, r.inv0.h, 0.05),
		"colisão: energia conservada");
	conferir(perto(r.inv1.m, 36.0, 0.01),
		"colisão: massa no meio 36");
	conferir(perto(r.inv1.p, r.inv0.p, 0.05),
		"colisão: momento no meio");
	// dispersão
	conferir(perto(-1.0 * 1.0 * 1.0, -1.0, 1e-12), "ω(1)=−1");
	const pac = dispersao_pacote();
	conferir(perto(pac.max0, 1.0, 1e-9), "pacote: máximo inicial 1");
	conferir(perto(pac.max1, 0.780624, 0.005),
		"pacote: máximo cai para 0.780624");
	conferir(perto(pac.rms0, 2.118963, 0.005), "pacote: RMS inicial");
	conferir(perto(pac.rms1, 7.267559, 0.05), "pacote: RMS cresce");
	conferir(perto(pac.centro1, -6.332593, 0.05),
		"pacote: centro anda com v_grupo");
	conferir(perto(pac.energia_ratio, 1.0, 1e-9),
		"pacote: energia conservada");
	// gráfico, página e API
	const svg = grafico_svg();
	conferir(strings::contains(svg, "<svg"), "grafico é SVG");
	conferir(strings::contains(svg, "quebra-mar"),
		"grafico tem quebra-mar");
	conferir(strings::contains(svg, "t = 10"),
		"grafico tem retrato final");
	const pag = pagina_html();
	conferir(strings::contains(pag, "A onda que não se desfaz"),
		"página tem slogan");
	conferir(strings::contains(pag, "CANAL DE NAVEGAÇÃO"),
		"página tem canal");
	conferir(strings::contains(api_json("resumo", 3.0),
		"\"linguagem\":\"Hare\""), "api resumo");
	conferir(strings::contains(api_json("onda", 3.0),
		"\"c\":1.000000"), "api onda c=1");
	conferir(strings::contains(api_json("onda", 12.0),
		"\"c\":4.000000"), "api onda c=4");
	conferir(strings::contains(api_json("colisao", 3.0),
		"\"fase_teoria\":1.098612"), "api colisão fase");
	conferir(strings::contains(api_json("dispersao", 3.0),
		"\"v_grupo\":-3.0"), "api dispersão");
	fmt::printfln("Testes internos: {}/{} passaram",
		testes_total - testes_falhas, testes_total)!;
	if (testes_falhas > 0) {
		os::exit(1);
	};
};

// ------------------------------------------------------------------

fn parse_amplitude(s: str) f64 = {
	const v = match (strconv::stof64(s)) {
	case let f: f64 => yield f;
	case => yield -1.0;
	};
	return v;
};

export fn main() void = {
	init_tabelas();
	if (len(os::args) < 2) {
		cmd_ajuda();
		return;
	};
	const cmd = os::args[1];
	if (cmd == "--version" || cmd == "versao") {
		fmt::printfln("ARA 393 1.0.0")!;
	} else if (cmd == "demo") {
		cmd_demo();
	} else if (cmd == "onda") {
		let a = 3.0;
		if (len(os::args) > 2) {
			a = parse_amplitude(os::args[2]);
		};
		if (a <= 0.0 || a > 30.0) {
			fmt::errorfln("erro: amplitude deve estar em (0, 30]")!;
			os::exit(2);
		};
		cmd_onda(a);
	} else if (cmd == "colisao") {
		cmd_colisao();
	} else if (cmd == "invariantes") {
		cmd_invariantes();
	} else if (cmd == "dispersao") {
		cmd_dispersao();
	} else if (cmd == "grafico") {
		fmt::printf("{}", grafico_svg())!;
	} else if (cmd == "pagina") {
		fmt::printf("{}", pagina_html())!;
	} else if (cmd == "api") {
		if (len(os::args) < 3) {
			fmt::errorfln("erro: api precisa de uma rota")!;
			os::exit(2);
		};
		let a = 3.0;
		if (len(os::args) > 3) {
			a = parse_amplitude(os::args[3]);
		};
		if (a <= 0.0 || a > 30.0) {
			fmt::errorfln("erro: amplitude deve estar em (0, 30]")!;
			os::exit(2);
		};
		fmt::printf("{}", api_json(os::args[2], a))!;
	} else if (cmd == "testes") {
		cmd_testes();
	} else if (cmd == "ajuda" || cmd == "--help" || cmd == "-h") {
		cmd_ajuda();
	} else {
		fmt::errorfln("erro: comando desconhecido: {}", cmd)!;
		cmd_ajuda();
		os::exit(2);
	};
};
