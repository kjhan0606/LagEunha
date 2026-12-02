#include "../gfs_unified_runtime.h"
#include<stdio.h>
#include<stdlib.h>
#include<stddef.h>
#include<string.h>
#include<math.h>
#include<mpi.h>

#ifdef _OPENMP
#include<omp.h>
#endif

#include "eunha.h"
#include "gfs_weight_checkpoint.h"
extern int gfs_weight_native_active(void);
typedef struct {unsigned long long steps;long double signed_sum,absolute_sum;double last_time;} GfsNativeU64Roundoff;
static GfsNativeU64Roundoff gfs_native_u64_roundoff;
void gfs_native_u64_roundoff_footer(void){
    fprintf(stderr,"[U64_ROUNDOFF_CUMULATIVE] accepted_steps=%llu last_time=%.17g signed_since_restart=%.17Lg abs_since_restart=%.17Lg\n",
        gfs_native_u64_roundoff.steps,gfs_native_u64_roundoff.last_time,
        gfs_native_u64_roundoff.signed_sum,gfs_native_u64_roundoff.absolute_sum);
}

#include "gfs_thermal64.h"

#include "voro.h"
#include "voro_eunha.h"
#include "nnost.h"
#include "gnnost.h"
#include "exam.h"
#include "exam2d.h"
#include "gfs_pair.h"
#include "../gfs_face_work.h"
#include "gfs_velocity_limiter.h"
#include "gfs_fixed_polygon_geometry.h"
#include "../gfs_material_ssprk2.h"
#include "gfs_material_stage_time.h"
#include "gfs_material_noh_boundary.h"
#include "../Cylinder/material_boundary.h"

/* Dual energy for the RK4 blend path. GFS_DUAL_ENERGY = eta > 0 turns it
 * on (default off). The entropy K = P/rho^gamma is stress.K. It is set from
 * P and rho on the first RK4 call when it is not positive, and SEDOV_PHASE1
 * keeps it adiabatic (dK = 0). A cell whose ie falls below eta * ie_K,
 * ie_K = K rho^gamma V/(gamma-1), takes ie_K instead of the P = 1e-6 floor.
 * A shock only raises ie above ie_K, so shocked gas is not touched. */
static double gfs_dual_energy_eta(void){
	static int cached = 0;
	static double eta = 0;
	if(!cached){
		const char *s = getenv("GFS_DUAL_ENERGY");
		eta = (s && s[0]) ? atof(s) : 0.0;
		if(!(eta > 0)) eta = 0;
		cached = 1;
	}
	return eta;
}

/* GIZMO-style entropy switch and half-limit for the RK4 blend path.
 * Both off by default. They act once per step, on the host, after the
 * final RK4 combination and the new Voronoi volumes, where GIZMO's kick
 * applies them (kicks.c, ENERGY_ENTROPY_SWITCH_IS_ACTIVE and the
 * "dEnt < 0.5 u" line). So they work on GPU runs too.
 *
 * GFS_ENTROPY_SWITCH=1   gravity-dominated cold cells, where
 *                        coef * m |g| h > max(0.5 ie_n, ie_E),
 *                        take the adiabatic ie = ie_n (V_n/V)^(gamma-1)
 *                        (K = P/rho^gamma held over the step) instead of
 *                        the energy-equation value ie_E. g is gravity only
 *                        (kepler_accel + GAS_ACC), h = sqrt(V).
 * GFS_ES_COEF            coef, default 0.01 (GIZMO).
 * GFS_HALF_LIMIT         0/1. ie < 0.5 ie_n becomes 0.5 ie_n. No floor
 *                        refill. Default: same as GFS_ENTROPY_SWITCH.
 *
 * ie_n and V_n are held in stress.E_inv_xx / E_inv_xy, which only the
 * LagMFM path (av_mode 4) uses, so they migrate with the particle. The
 * switch is disabled for av_mode 4 and entropy_mode 1. */
#define GFS_ES_IE0(p) ((p).stress.E_inv_xx)
#define GFS_ES_V0(p)  ((p).stress.E_inv_xy)
static int gfs_es_on = -1, gfs_half_on = -1;
static double gfs_es_coef = 0.01;
static void gfs_es_config(void){
	if(gfs_es_on >= 0) return;
	const char *s = getenv("GFS_ENTROPY_SWITCH");
	gfs_es_on = (s && s[0] && atoi(s) > 0) ? 1 : 0;
	s = getenv("GFS_ES_COEF");
	if(s && s[0] && atof(s) > 0) gfs_es_coef = atof(s);
	s = getenv("GFS_HALF_LIMIT");
	gfs_half_on = (s && s[0]) ? (atoi(s) > 0 ? 1 : 0) : gfs_es_on;
}

/* GFS_LAGUERRE_ROTATION=1 extends the face-rotation correction of the face
 * normal speed (voronoi_face_rotation) to Laguerre faces (w2_i != w2_j or
 * either nonzero). Default 0: the correction stays w = 0 only, as before.
 * A Laguerre face is still perpendicular to e = (x_j - x_i)/d, so
 *   u_n(c_f) = u_n(a) - u_ij·(c_f - a)/d,
 * where a = x_i + fact1 (x_j - x_i), fact1 = (1 + (w2_i - w2_j)/d^2)/2, is
 * the anchor point whose velocity get2dUpqradRk4 returns. For w = 0,
 * fact1 = 1/2 and a is the midpoint. The GPU force path reads the same
 * variable (exam_gpu_extract.c, GPUPhysicsParams.laguerre_rot). */
/* GFS_FACE_CHARGE_LIMIT=1 (default 0): apply gfs_pair_charge_limit to the
 * whole face pressure, not only the pair part. A cell that the face sweeps
 * outward (s_i = (u_face - v_i)·dS > 0) then pays at most ie/6 per step on
 * that face. Near the Kepler centre the face-centroid rotation term makes a
 * cold cell expand against a hot neighbour's pressure (P* ~ P_j ~ 100 P_i),
 * which drains it to the stage floor. The cap is symmetric in i and j
 * (same P on both ends), so momentum and energy stay pairwise conserved;
 * it weakens the force between the two cells while it is active. Policy,
 * so off by default. GPU: GPUPhysicsParams.face_charge. */
/* GFS_GEOM_FACE_VEL=1 (default 0): the work and energy terms use the
 * geometric face velocity (midpoint velocity + rotation term, the velocity
 * the Voronoi face actually moves with) on every face. HLL/HLLC still
 * supply p*; their v_n* is no longer used as the face velocity on the
 * phase1 extreme and riemann_vstar faces. GPU: GPUPhysicsParams.geom_fv. */
static int gfs_geom_fv_on(void){
	static int on = -1;
	if(on < 0){ const char *e = getenv("GFS_GEOM_FACE_VEL"); on = (e && atoi(e) > 0) ? 1 : 0; }
	return on;
}
static int gfs_face_charge_on(void){
	static int on = -1;
	if(on < 0){
		const char *s = getenv("GFS_FACE_CHARGE_LIMIT");
		on = (s && s[0] && atoi(s) > 0) ? 1 : 0;
	}
	return on;
}

static int gfs_laguerre_rotation_on(void){
	static int on = -1;
	if(on < 0){
		const char *s = getenv("GFS_LAGUERRE_ROTATION");
		on = (s && s[0] && atoi(s) > 0) ? 1 : 0;
	}
	return on;
}

/* GFS_W2_LINEAR=1 (default 0; CPU RK4 blend path, GAS kappa > 0 only).
 * Books the face motion caused by the weight change in P dV.
 * Default path: W is recomputed from each RK4 stage state, the face speed
 * uses (w_stage - w_n)/dt_old clamped by c_s (about half of the weight
 * motion over a step), and W jumps at the end of the step after the
 * end-of-step volume update. None of the jump enters P dV.
 * With the flag, each particle gets one rate per step,
 *   Wdot = (W_target - W_n)/dt_old,  |Wdot| <= 2 c_s max(w_n, w_target),
 * with W_target from getw2forHydroParticle + applyW2Controls on the state
 * at the start of the step (a one-step relaxation toward the target).
 * The target is capped at w2ceil/2 (margin for the nearest-neighbour
 * ceiling). Stage k uses W = W_n + c_k Dt Wdot (c = 0, 1/2, 1/2, 1), the step ends
 * at W_n + Dt Wdot before the volume update, and the face speed carries
 * exactly (Wdot_i - Wdot_j)/(2d) (w2old = w2 in the stages, so the lagged
 * term in get2dUpqradRk4 is zero). Wdot is held in w2hydro while active.
 * GPU: GPUPhysicsParams.w2lin, and the uploaded w2old array carries Wdot
 * (exam_gpu_extract.c fillParticleSoA, dev_get2dUpqradRk4). */
static int gfs_w2lin_active = 0;
int gfs_w2lin_is_active(void){ return gfs_w2lin_active; }
static int gfs_w2lin_on(void){
	static int on = -1;
	if(on < 0){
		const char *s = getenv("GFS_W2_LINEAR");
		on = (s && s[0] && atoi(s) > 0) ? 1 : 0;
	}
	return on;
}
/* GFS_DYN_W2=1 (default 0; scheme 3, Laguerre + dynamic weights,
 * code_review.md 2(c); CPU RK4 blend path, av_mode 5, kappa = 0, 1 rank).
 * Each RK4 stage solves the weighted least squares
 *   min sum_f a_f (Wdot_p - Wdot_q - b_f)^2,
 *   b_f = 2 d (v*_f - n.ubar - rot_f) + (W_p - W_q) ddot/d,
 * (graph Laplacian L_a Wdot = B^T A b, Jacobi-PCG, zero mean) with v*_f the
 * HLL face speed (cell states along e; GFS_DYN_W2_MID=1: mid-plane speed on
 * ordinary faces). a_f = A_f * GFS_DYN_W2_RATIO on extreme faces
 * (P_max > GFS_DYN_W2_PX * P_min, default 100), A_f elsewhere.
 * W is a state variable: stage W = W_n + c Dt Wdot_prev, final
 * W_n + Dt (k1 + 2k2 + 2k3 + k4)/6, shifted so min W = 0 (only differences
 * enter the geometry). The face speed carries (Wdot_p - Wdot_q)/(2d) and the
 * rotation term, and the work uses this realised speed (as GFS_GEOM_FACE_VEL).
 * Cell validity |W_p - W_q| < (1 - GFS_DYN_W2_DELTA) d^2 (default 0.2):
 * Dt limit from the K1 rates, ((1-delta) d^2 - |dW|)/(d|dW|/dt - (1-delta) d(d^2)/dt),
 * logged as bound=1 / nbind; past (1 - 2 delta) d^2 a face switches to a
 * barrier target (keep dW/d^2, relax over dt_old) with weight
 * a_f * GFS_DYN_W2_BARRIER (default 1000), logged as nbar.
 * Other knobs: GFS_DYN_W2_TOL (CG rel. tol, 1e-10), GFS_DYN_W2_MAXIT (2000),
 * GFS_DYN_W2_OMP=1 (OpenMP face collection).
 * [DYNW2] per step: ||r||/||b|| on extreme and ordinary faces (sums over
 * the 4 stages), rms (realised - v*) on extreme faces from the solve
 * (rms_dv_ext) and from the force loop (rms_dv_ext_force), rms_dv_ord,
 * CG iterations, max |dW|/d^2, invalid faces, Dt limit.
 * Single rank only (the solve is global; not active when NID > 1).
 * No GPU path: CPU only, inactive when the GPU is enabled. */
static int gfs_dynw2_active = 0;
static double *dyn_wd = NULL, *dyn_k[4] = {NULL,NULL,NULL,NULL};
static size_t dyn_cap = 0;
static double dyn_fchk_s2 = 0; static long dyn_fchk_n = 0;
static int gfs_dynw2_on(void){
	static int on = -1;
	if(on < 0){ const char *s = getenv("GFS_DYN_W2"); on = (s && s[0] && atoi(s) > 0) ? 1 : 0; }
	return on;
}
static double gfs_env_d(const char *k, double def){
	const char *s = getenv(k); return (s && s[0]) ? atof(s) : def;
}
static void dyn_ensure(size_t max_id){
	size_t k;
	if(max_id < dyn_cap) return;
	size_t nc = max_id + 1 + max_id/4;
	dyn_wd = (double*)realloc(dyn_wd, nc*sizeof(double));
	for(k=dyn_cap;k<nc;k++) dyn_wd[k] = 0;
	int s;
	for(s=0;s<4;s++){
		dyn_k[s] = (double*)realloc(dyn_k[s], nc*sizeof(double));
		for(k=dyn_cap;k<nc;k++) dyn_k[s][k] = 0;
	}
	dyn_cap = nc;
}
static inline double dyn_wdot(treevorork4particletype *p){
	size_t id = (size_t)PINDX(p);
	return (PINDX(p) != MAX_INDEX && id < dyn_cap) ? dyn_wd[id] : 0;
}
/* GFS_VOL_AUDIT=1 (default 0, diagnostic, 1 rank): per step, compare the
 * geometric volume change of each cell (tessellation at the start of step
 * n+1 minus that at the start of step n, so end-of-step weight jumps are
 * included) with the volume change booked by the face velocities used in
 * the energy equation (RK4-weighted sum of face u·dS). Prints [VAUD] with
 * sum|res|/sumV and the unbooked work sum P|res| per step and cumulative. */
static int gfs_vaud_on(void){
	static int on = -1;
	if(on < 0){
		const char *s = getenv("GFS_VOL_AUDIT");
		on = (s && s[0] && atoi(s) > 0) ? 1 : 0;
	}
	return on;
}
static size_t vaud_cap = 0;
static double *vaud_rate = NULL, *vaud_book = NULL, *vaud_vprev = NULL;
static char *vaud_have = NULL;
static void vaud_ensure(size_t id){
	if(id < vaud_cap) return;
	size_t nc = id + id/4 + 64, k;
	vaud_rate  = (double*)realloc(vaud_rate,  nc*sizeof(double));
	vaud_book  = (double*)realloc(vaud_book,  nc*sizeof(double));
	vaud_vprev = (double*)realloc(vaud_vprev, nc*sizeof(double));
	vaud_have  = (char*)realloc(vaud_have, nc);
	for(k=vaud_cap;k<nc;k++){ vaud_rate[k] = vaud_book[k] = vaud_vprev[k] = 0; vaud_have[k] = 0; }
	vaud_cap = nc;
}

#ifdef USE_CUDA
#include "exam_gpu.h"
/* Forward declaration — full signature matches exam_gpu_extract.c */
double getAccVoro2DBlend_GPU(
    SimParameters *simpar,
    postype xmin, postype ymin, postype xmax, postype ymax,
    postype OrderOfAccuracy, postype Courant, postype Gamma,
    void (*paddingAllTreeParticles)(SimParameters *, postype),
    Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
    treevorork4particletype *(*find2DCellBP)(SimParameters *, int, int, int *),
    void (*mkLinkedList2D)(SimParameters *, postype, postype, postype, postype, postype,
        void (*)(SimParameters *, postype)));
double getAccVoro2DBlend_GPU_validate(
    SimParameters *simpar,
    postype xmin, postype ymin, postype xmax, postype ymax,
    postype OrderOfAccuracy, postype Courant, postype Gamma,
    void (*paddingAllTreeParticles)(SimParameters *, postype),
    Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
    treevorork4particletype *(*find2DCellBP)(SimParameters *, int, int, int *),
    void (*mkLinkedList2D)(SimParameters *, postype, postype, postype, postype, postype,
        void (*)(SimParameters *, postype)));
/* GPU nearest-neighbor (replaces det2d_dpqRK4 for Voronoi av_modes) */
void det2d_dpqRK4_GPU(
    SimParameters *simpar,
    postype xmin, postype ymin, postype xmax, postype ymax,
    void (*paddingAllTreeParticles)(SimParameters *, postype),
    void mkLinkedList2D(SimParameters *, postype, postype, postype, postype, postype,
        void (*)(SimParameters *, postype)));
/* LagMFM GPU wrappers (exam_gpu_extract.c) */
void updateDenW2Pressure2D_LagMFM_GPU(
    SimParameters *simpar,
    postype xmin, postype ymin, postype xmax, postype ymax,
    postype Gamma,
    void (*paddingAllTreeParticles)(SimParameters *, postype),
    void mkLinkedList2D(SimParameters *, postype, postype, postype, postype, postype,
        void (*)(SimParameters *, postype)),
    postype Dtime);
double getAccVoro2D_LagMFM_GPU(
    SimParameters *simpar,
    postype xmin, postype ymin, postype xmax, postype ymax,
    postype OrderOfAccuracy, postype Courant, postype Gamma,
    void (*paddingAllTreeParticles)(SimParameters *, postype),
    void mkLinkedList2D(SimParameters *, postype, postype, postype, postype, postype,
        void (*)(SimParameters *, postype)));
#endif


inline postype getw2forHydroParticle(SimParameters *simpar, treevorork4particletype *bp,
		postype Dtime){
	/* Kappa = 0 is pure Voronoi. A NaN from pow() must not leak into w2,
	 * or the neighbor clip turns it into d_nn^2 and the face leaves the midpoint. */
	if(GAS_Kappa(simpar) == 0) return (postype)0;
//	postype w1old = sqrt(bp->w2old);
	postype gamma = GAS_GAMMA(simpar);
	int ndim = NDIM(simpar);
	if(1){
		postype base = GAS_Kappa(simpar)*GAS_Kappa(simpar)*
			GAS_dMean(simpar)*GAS_dMean(simpar);
		postype q;
		int mode = GAS_W2MODE(simpar);
		if(mode == 1){
			/* Entropy-A power-law: w2 ∝ A^w2Power, A = P/rho^gamma. */
			postype A = bp->pressure / pow((postype)bp->den, gamma);
			q = pow(A * GAS_invw2Scale(simpar), GAS_w2Power(simpar));
		} else if(mode == 2){
			/* Specific-entropy additive: w2 = base * (1 + beta*(s - s_ref)/s_scale).
			 * s = ln(P/rho^gamma). Bounded perturbation, no pow. */
			postype s_local = log(bp->pressure / pow((postype)bp->den, gamma));
			postype s_scale = GAS_W2SSCALE(simpar);
			if(s_scale <= 0) s_scale = 1.0;  /* safety */
			q = 1.0 + GAS_W2SBETA(simpar) * (s_local - GAS_W2SREF(simpar)) / s_scale;
			if(q < 0.1) q = 0.1;  /* clamp to avoid pathological w2 near zero */
		} else if(mode == 3){
			/* Pressure + volume-equalization hybrid (Arepo-Laguerre).
			 * q = q_P · q_V where q_V drives V_i toward Vmean = dMean^ndim.
			 * γ = 0 recovers mode 0 exactly. Multiplicative form keeps the
			 * pressure-tracking baseline; q_V is a bounded mesh-quality knob. */
			postype q_P = pow(bp->pressure * GAS_invw2Scale(simpar), GAS_w2Power(simpar));
			postype Vmean = pow((postype)GAS_dMean(simpar), (postype)ndim);
			postype Vi = (postype)bp->volume;
			postype q_V = 1.0;
			if(Vmean > 0 && Vi > 0){
				q_V = 1.0 + GAS_W2VOLGAMMA(simpar) * (Vmean - Vi) / Vmean;
				if(q_V < 0.1) q_V = 0.1;   /* lower clamp */
				if(q_V > 10.0) q_V = 10.0; /* upper clamp */
			}
			q = q_P * q_V;
		} else if(mode == 4 || mode == 5 || mode == 6){
			/* cs-based adaptive Laguerre weight (per-particle).
			 * Asymmetric response: cells with high cs (active/post-shock) grow
			 * their Laguerre weight, cells with low cs (ambient) stay near-Voronoi.
			 * Cascading propagation: shock arrival raises cs, raises w2,
			 * shifts Laguerre boundary toward downstream neighbor.
			 * Mode 4 (A): linear         length = α·cs·dMean
			 * Mode 5 (B): Padé saturate   length = α·cs·dMean / (1 + α·cs/β)  (→ β·dMean)
			 * Mode 6 (C): power-law       length = α·cs^p·dMean
			 * Note: 'base' (Kappa²·dMean²) is replaced — these formulas
			 * compute length² directly. We bypass Kappa here. */
			postype alpha = (postype)GAS_W2ALPHA(simpar);
			postype cs    = (postype)bp->csound;
			postype dM    = (postype)GAS_dMean(simpar);
			postype length;
			if(mode == 4){
				length = alpha * cs * dM;
			} else if(mode == 5){
				postype beta = (postype)GAS_W2BETA(simpar);
				postype f    = alpha * cs;
				if(beta <= 0) beta = 0.5;  /* safety */
				length = (f * dM) / (1.0 + f / beta);
			} else { /* mode == 6 */
				postype p = (postype)GAS_W2CSEXP(simpar);
				if(p <= 0) p = 1.0;
				postype cs_pow = (cs > 0) ? pow(cs, p) : 0.0;
				length = alpha * cs_pow * dM;
			}
			return length * length;
		} else if(mode == 7){
			/* dK-based source-driven Laguerre weight (mode D).
			 * Heating-expansion equilibrium: cells with positive entropy source
			 * (NS-stress + conduction inflow > 0) expand their Laguerre weight,
			 * pushing boundary outward → V↑ → ρ↓ → P=K·ρ^γ ↓ → relief.
			 *   length² = (α·dM)² · (1 + β·max(0,η))
			 *   η = max(0, dK/K) · (dM/cs)        [relative heating per sound crossing]
			 * Asymmetric: cooling (dK<0) gives baseline (α·dM)²; only heating expands.
			 * Requires av_mode>=1 entropy_mode=1 (stress fields). Otherwise baseline only.
			 */
			postype alpha = (postype)GAS_W2ALPHA(simpar);
			postype dM    = (postype)GAS_dMean(simpar);
			postype length0 = alpha * dM;
			postype eta = 0.0;
			postype beta = 0.0;
			if(GAS_AVMODE(simpar) >= 1 && GAS_ENTROPY_MODE(simpar) == 1){
				treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)bp;
				beta            = (postype)GAS_W2DKBETA(simpar);
				postype etamx   = (postype)GAS_W2DKETAMAX(simpar);
				postype dKv     = (postype)sbp->stress.dK;
				postype K       = (postype)sbp->stress.K;
				postype K_floor = (postype)GAS_K_FLOOR(simpar);
				postype cs      = (postype)bp->csound;
				if(dKv > 0 && cs > 0){
					postype Ksafe = (K > K_floor) ? K : K_floor;
					eta = (dKv / Ksafe) * (dM / cs);
					if(etamx > 0 && eta > etamx) eta = etamx;
				}
			}
			return length0 * length0 * (1.0 + beta * eta);
		} else if(mode == 8){
			/* Local pressure contrast, bounded (default off; w2_mode 8).
			 *   x = P_i / Pbar_i, Pbar_i = face-length-weighted mean of the
			 *   neighbour pressures (avgNeighboringPressure, last tessellation),
			 *   q = x^a / (1 + x^a), a = w2Power, so 0 < q < 1.
			 * Uniform pressure gives q = 1/2 on every cell: W is uniform and
			 * the mesh is exactly Voronoi, with no dependence on a global
			 * pressure scale. Across a jump the high-pressure side tends to
			 * q = 1 and the low side to 0, so |W_p - W_q| < base = kappa^2 dMean^2
			 * and the face moves toward the low-pressure (upstream) side, as
			 * the HLL shock speed does. */
			postype Pn = bp->avgNeighboringPressure;
			postype x = (Pn > 0 && bp->pressure > 0) ? bp->pressure / Pn : (postype)1;
			postype xa = pow(x, GAS_w2Power(simpar));
			q = xa / (1 + xa);
			if(!(q >= 0)) q = 0.5;   /* NaN guard */
		} else {
			/* Mode 0 (default): pressure-based power-law. */
			q = pow(bp->pressure * GAS_invw2Scale(simpar), GAS_w2Power(simpar));
		}
		return base * q;
	}
	else {
		postype w1 = sqrt(bp->w2);
		postype exponent = 1./(ndim*gamma);
		postype dw = GAS_w2Power(simpar)*(pow(bp->pressure/bp->avgNeighboringPressure, exponent)-1)*w1;

		postype shift = bp->csound*Dtime;
		if(PINDX(bp)==16384) 
			DEBUGPRINT("P%d has w1= %g, exponent= %g, dw= %g, shift= %g, Cs= %g Dtime= %g\n", 
					MYID(simpar), w1, exponent, dw, shift, bp->csound, Dtime); 
		if(dw > 0) dw = MIN(dw, shift);
		else dw = MAX(dw, -shift);
		w1 = w1+dw;
		postype w2 = w1*w1;
		return w2;
	}
}

/* Apply w2 control mechanisms: floor, relaxation, rate limiter, ceiling.
 * In 2D, w2ceil is a hard geometric constraint (cell degenerates if exceeded),
 * so ceiling MUST be applied last — rate limiter must not push w2 above w2ceil.
 * (This differs from 1D where ceiling is soft and rate limiter comes after.)
 * Call AFTER getw2forHydroParticle sets bp->w2hydro. */
static inline void applyW2Controls(SimParameters *simpar, treevorork4particletype *bp, postype Dtime){
	postype w2 = bp->w2hydro;

	/* 1. Floor: w >= w2_floor_frac * dMean */
	postype w2ff = GAS_W2FLOORFRAC(simpar);
	if(w2ff > 0){
		postype wf = w2ff * GAS_dMean(simpar);
		postype w2floor = wf * wf;
		if(w2 < w2floor) w2 = w2floor;
	}

	/* 2. Relaxation: exponential smoothing toward target */
	postype w2rt = GAS_W2RELAXTAU(simpar);
	if(w2rt > 0 && Dtime > 0){
		postype ci = fmax(bp->csound, 1e-10);
		postype tau = w2rt * GAS_dMean(simpar) / ci;
		postype alpha_r = fmin(1.0, Dtime / tau);
		postype w2_old = (bp->w2old > 0) ? bp->w2old : w2;
		w2 = w2_old + alpha_r * (w2 - w2_old);
	}

	/* 3. Rate limiter: |Δw2/w2_old| ≤ w2_rate_max */
	postype w2rm = GAS_W2RATEMAX(simpar);
	if(w2rm > 0 && bp->w2old > 0){
		postype w2_hi = bp->w2old * (1.0 + w2rm);
		postype w2_lo = bp->w2old * (1.0 - w2rm);
		if(w2_lo < 0) w2_lo = 0;
		if(w2 > w2_hi) w2 = w2_hi;
		if(w2 < w2_lo) w2 = w2_lo;
	}

	bp->w2hydro = w2;

	/* 4. Ceiling: w2 ≤ w2ceil (MUST be last — hard geometric constraint in 2D) */
	bp->w2 = MIN(w2, bp->w2ceil);
}

// *_w2Masure2D are obsolete and instead use getw2forHydroParticle.
double kh_w2Measure2D(SimParameters *simpar, double dmean, double pressure,double rho){
#define p0_w2 2.5
#define rho0_w2 1.
    double res = GAS_Kappa(simpar)*dmean*pow(pressure/p0_w2*rho0_w2/rho,0.5);
    double res2 = res*res;
    return res2;
#undef p0_w2
#undef rho0_w2
}

double kp_w2Measure2D(SimParameters *simpar, double dmean, double pressure,double rho){
#define p0_w2 2.5
#define rho0_w2 1.
    double res = GAS_Kappa(simpar)*dmean*pow(pressure/p0_w2*rho0_w2/rho,0.5);
    double res2 = res*res;
    return res2;
#undef p0_w2
#undef rho0_w2
}

double rt_w2Measure2D(SimParameters *simpar, double dmean, double pressure,double rho){
#define p0_w2 2.5
#define rho0_w2 1.
    double res = GAS_Kappa(simpar)*dmean*pow(pressure/p0_w2*rho0_w2/rho,0.5);
    double res2 = res*res;
    return res2;
#undef p0_w2
#undef rho0_w2
}

double cyl_w2Measure2D(SimParameters *simpar, double dmean, double pressure,double rho){
#define p0_w2 71.42857
#define rho0_w2 1.
    double res = GAS_Kappa(simpar)*dmean*pow(pressure/p0_w2*rho0_w2/rho,0.5);
    double res2 = res*res;
    return res2;
#undef p0_w2
#undef rho0_w2
}

double gl2d_w2Measure(SimParameters *simpar, double dmean, double pressure,double rho){
#define p0_w2 1.
#define rho0_w2 1.
    double res = GAS_Kappa(simpar)*dmean*pow(pressure/p0_w2*rho0_w2/rho,0.5);
    double res2 = res*res;
    return res2;
#undef p0_w2
#undef rho0_w2
}




void ex2d_findCentroid(TStruct *thisNode){
    TPtlStruct *nodeparticles = (TPtlStruct*)thisNode->daughter;
    thisNode->monox = thisNode->monoy = 0;
    thisNode->mass = 0;
    TPtlStruct *p2ptl;
    for(p2ptl=nodeparticles;p2ptl;p2ptl=p2ptl->sibling){
		postype mass = p2ptl->mass;
        thisNode->mass += mass;
        thisNode->monox += mass* p2ptl->x;
        thisNode->monoy += mass* p2ptl->y;
    }
    thisNode->monox = thisNode->monox/thisNode->mass;
    thisNode->monoy = thisNode->monoy/thisNode->mass;
}

void ex3d_findCentroid(TStruct *thisNode){
    TPtlStruct *nodeparticles = (TPtlStruct*)thisNode->daughter;
    thisNode->monox = thisNode->monoy = thisNode->monoz = 0;
    thisNode->mass = 0;
    TPtlStruct *p2ptl;
    for(p2ptl=nodeparticles;p2ptl;p2ptl=p2ptl->sibling){
		postype mass = p2ptl->mass;
        thisNode->mass += mass;
        thisNode->monox += mass * p2ptl->x;
        thisNode->monoy += mass * p2ptl->y;
        thisNode->monoz += mass * p2ptl->z;
    }
    thisNode->monox = thisNode->monox/thisNode->mass;
    thisNode->monoy = thisNode->monoy/thisNode->mass;
    thisNode->monoz = thisNode->monoz/thisNode->mass;
}


void ex2d_findCellSize(TStruct *thisNode){
    TPtlStruct *nodeparticles = (TPtlStruct *) thisNode->daughter;
    PosType distmax = -1.e20;
    TPtlStruct *p2ptl;
    for(p2ptl=nodeparticles;p2ptl;p2ptl=p2ptl->sibling){
        PosType tmpx = p2ptl->x - thisNode->monox;
        PosType tmpy = p2ptl->y - thisNode->monoy;
        PosType tmpdist2 = tmpx*tmpx + tmpy*tmpy;
        distmax = MAX(distmax, tmpdist2);
    }
    thisNode->nodesize = sqrt(distmax);
}

void ex3d_findCellSize(TStruct *thisNode){
    TPtlStruct *nodeparticles = (TPtlStruct *) thisNode->daughter;
    PosType distmax = -1.e20;
    TPtlStruct *p2ptl;
    for(p2ptl=nodeparticles;p2ptl;p2ptl=p2ptl->sibling){
        PosType tmpx = p2ptl->x - thisNode->monox;
        PosType tmpy = p2ptl->y - thisNode->monoy;
        PosType tmpz = p2ptl->z - thisNode->monoz;
        PosType tmpdist2 = tmpx*tmpx + tmpy*tmpy + tmpz*tmpz;
        distmax = MAX(distmax, tmpdist2);
    }
    thisNode->nodesize = sqrt(distmax);
}



void ex2d_idivision(TStruct *thisNode, TStruct *tmpNode){
    TPtlStruct *nodeparticles = thisNode->daughter;
    TPtlStruct *p2ptl;
    for(p2ptl=nodeparticles;p2ptl;) {
        int mx = (p2ptl->x>thisNode->monox ? 1:0);
        int my = (p2ptl->y>thisNode->monoy ? 1:0);
        int mnode = mx + 2*my;
        tmpNode[mnode].Nparticle ++;
        TPtlStruct *tmpptr = (TPtlStruct *)tmpNode[mnode].daughter;
        TPtlStruct *tmpptr2 = p2ptl->sibling;
        tmpNode[mnode].daughter = (void *)p2ptl;
        p2ptl->sibling = tmpptr;
        p2ptl = tmpptr2;
    }
}

void ex3d_idivision(TStruct *thisNode, TStruct *tmpNode){
    TPtlStruct *nodeparticles = thisNode->daughter;
    TPtlStruct *p2ptl;
    for(p2ptl=nodeparticles;p2ptl;) {
        int mx = (p2ptl->x>thisNode->monox ? 1:0);
        int my = (p2ptl->y>thisNode->monoy ? 1:0);
        int mz = (p2ptl->z>thisNode->monoz ? 1:0);
        int mnode = mx + 2*(my + 2*mz);
        tmpNode[mnode].Nparticle ++;
        TPtlStruct *tmpptr = (TPtlStruct *)tmpNode[mnode].daughter;
        TPtlStruct *tmpptr2 = p2ptl->sibling;
        tmpNode[mnode].daughter = (void *)p2ptl;
        p2ptl->sibling = tmpptr;
        p2ptl = tmpptr2;
    }
}

int nearest2dOpen(void *p, TStruct *tree, postype mindist){
	TPtlStruct *point = (TPtlStruct*)p;
	postype tmpx = point->x - tree->monox;
	postype tmpy = point->y - tree->monoy;
	postype dist2 = tmpx*tmpx + tmpy * tmpy;
	postype dist = sqrt(dist2);
	if( (dist- tree->nodesize) > mindist) return NO;
	else return YES;
}

/* 5-argument nearOpen callback for find_GNear k-NN search */
int near2dOpen_kNN(void *p, TStruct *tree, int npneigh, PosType maxdist, int K){
	if(npneigh >= K){
		TPtlStruct *pt = (TPtlStruct*)p;
		PosType dx = pt->x - tree->monox, dy = pt->y - tree->monoy;
		if(sqrt(dx*dx + dy*dy) - tree->nodesize > maxdist) return NO;
	}
	return YES;
}

int nearest3dOpen(void *p, TStruct *tree, postype mindist){
    TPtlStruct *point = (TPtlStruct*)p;
    postype tmpx = point->x - tree->monox;
    postype tmpy = point->y - tree->monoy;
    postype tmpz = point->z - tree->monoz;
    postype dist2 = tmpx*tmpx + tmpy * tmpy + tmpz *tmpz;
    postype dist = sqrt(dist2);
    if( dist- tree->nodesize > mindist) return NO;
    else return YES;
}


postype ex2d_dist(void *p, void *pp){
	TPtlStruct *point = (TPtlStruct*)p;
	TPtlStruct *neigh = (TPtlStruct *)pp;
	postype tmpx = point->x - neigh->x;
	postype tmpy = point->y - neigh->y;
	postype d2 = tmpx*tmpx + tmpy*tmpy;
	return d2;
}

postype ex3d_dist(void *p, void *pp){
    TPtlStruct *point = (TPtlStruct*)p;
    TPtlStruct *neigh = (TPtlStruct *)pp;
    postype tmpx = point->x - neigh->x;
    postype tmpy = point->y - neigh->y;
    postype tmpz = point->z - neigh->z;
    postype d2 = tmpx*tmpx + tmpy*tmpy + tmpz*tmpz;
    return d2;
}



void det2d_dpq(
		SimParameters *simpar, 
		void (*paddingAllTreeParticles)(SimParameters *, postype) 
		){
	treevoroparticletype *bp = VORO_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;

	{
		postype cellsize = HydroGridSize(simpar);
    	paddingAllTreeParticles(simpar, cellsize);
	}
	int mp = VORO_NPAD(simpar);

	TPtlStruct *ptl = (TPtlStruct*)my_malloc(sizeof(TPtlStruct)*(np+mp));
	int nnode = np+mp;
	TStruct *tree = (TStruct *)my_malloc(sizeof(TStruct)*nnode*2);

	postype xmin,ymin,xmax,ymax;
	xmin = ymin = 1.e20;
	xmax = ymax = -1.e20;
	// this is for the local-domain particles.
	for(i=0;i<np;i++){
		ptl[i].x = bp[i].x;
		ptl[i].y = bp[i].y;
		ptl[i].mass = bp[i].mass; /* in this case mass */
		ptl[i].sibling = ptl + i+1;
		ptl[i].type = TYPE_PTL;
		ptl[i].indx = i;
		xmin = MIN(xmin, bp[i].x);
		ymin = MIN(ymin, bp[i].y);
		xmax = MAX(xmax, bp[i].x);
		ymax = MAX(ymax, bp[i].y);
	}

	// this is for the boundary ghost particles.
	bp = VORO_TBPP(simpar);
	for(i=0;i<mp;i++){
		ptl[np+i].x = bp[i].x;
		ptl[np+i].y = bp[i].y;
		ptl[np+i].mass = bp[i].mass; /* in this case mass */
		ptl[np+i].sibling = ptl + np+i+1;
		ptl[np+i].type = TYPE_PTL;
		ptl[np+i].indx = np+i;
	}
	// terminate the particle sibling pointer
	ptl[np+mp-1].sibling = NULL;
	// tree node has a pointer (daughter) linked to the first particle.
	tree->daughter = ptl;
	// total number of particles linked to the tree node is (np+mp).
	tree->Nparticle = np+mp;

	Make_GNN_Tree(tree, nnode, ex2d_idivision, ex2d_findCentroid,
			ex2d_findCellSize, RECURSIVE);

	// back to the local-domain particles
	bp = VORO_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<np;i++){ 
		bp[i].w2ceil = find_GNearest(ptl+i,  tree, nearest2dOpen, ex2d_dist);
		bp[i].w2 = MIN(bp[i].w2, bp[i].w2ceil);
	}

	my_free(ptl);
	my_free(tree);
	my_free(VORO_TBPP(simpar));
	if(0){
		postype mindpq,maxdpq;
		mindpq = 1.e20;
		maxdpq = -1.e20;
		for(i=0;i<np;i++){
			mindpq = MIN(mindpq, bp[i].w2ceil);
			maxdpq = MAX(maxdpq, bp[i].w2ceil);
		}
		DEBUGPRINT("P%d passed the finding of dpq: min/max= %g %g\n",MYID(simpar), mindpq,maxdpq);
	}
}

void det3d_dpq(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype)
		){
    treevoroparticletype *bp = VORO_TBP(simpar);
    int np = VORO_NP(simpar);

	{
		postype cellsize = HydroGridSize(simpar);
    	paddingAllTreeParticles(simpar, cellsize);

	}
	int mp = VORO_NPAD(simpar);

    TPtlStruct *ptl = (TPtlStruct*)my_malloc(sizeof(TPtlStruct)*(np+mp));
    int nnode = np+mp;
    TStruct *tree = (TStruct *)my_malloc(sizeof(TStruct)*nnode*2);
    int i;

    for(i=0;i<np;i++){
        ptl[i].x = bp[i].x;
        ptl[i].y = bp[i].y;
        ptl[i].z = bp[i].z;
		ptl[i].mass = bp[i].mass;
        ptl[i].sibling = ptl + i+1;
        ptl[i].type = TYPE_PTL;
        ptl[i].indx = i;
    }

	bp = VORO_TBPP(simpar);
	for(i=0;i<mp;i++){
		ptl[np+i].x = bp[i].x;
		ptl[np+i].y = bp[i].y;
		ptl[np+i].z = bp[i].z;
		ptl[np+i].mass = bp[i].mass; /* in this case mass */
		ptl[np+i].sibling = ptl + np+i+1;
		ptl[np+i].type = TYPE_PTL;
		ptl[np+i].indx = np+i;
	}
	ptl[np+mp-1].sibling = NULL;
    tree->daughter = ptl;
    tree->Nparticle = np+mp;

    Make_GNN_Tree(tree, nnode, ex3d_idivision, ex3d_findCentroid,
            ex3d_findCellSize, RECURSIVE);

	// back to the local-domain particles
	bp = VORO_TBP(simpar);

#ifdef _OPENMP
#pragma omp parallel for
#endif
    for(i=0;i<np;i++){
        bp[i].w2ceil = find_GNearest(ptl+i,  tree, nearest3dOpen, ex3d_dist);
    }
    my_free(ptl);
    my_free(tree);
	my_free(VORO_TBPP(simpar));
}
void det2d_dpqRK4(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype) ){
	/* Stride-aware: p_size may differ from sizeof(treevorork4particletype)
	   when stress particles are active (av_mode >= 1). */
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;

	int mp;
	{
		postype cellsize = HydroGridSize(simpar);
    	paddingAllTreeParticles(simpar, cellsize);
		mp = VORO_NPAD(simpar);
	}

	TPtlStruct *ptl = (TPtlStruct*)my_malloc(sizeof(TPtlStruct)*(np+mp));
	int nnode = np+mp;
	TStruct *tree = (TStruct *)my_malloc(sizeof(TStruct)*nnode*2);

	/* Refresh after padding (may realloc) */
	bp_raw = (char*)VORORK4_TBP(simpar);

	postype xmin,ymin,xmax,ymax;
	xmin = ymin = 1.e20;
	xmax = ymax = -1.e20;
	// this is for the local-domain particles.
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		ptl[i].x = bpi->x;
		ptl[i].y = bpi->y;
		ptl[i].mass = bpi->mass; /* in this case mass */
		ptl[i].sibling = ptl + i+1;
		ptl[i].type = TYPE_PTL;
		ptl[i].indx = i;
		xmin = MIN(xmin, bpi->x);
		ymin = MIN(ymin, bpi->y);
		xmax = MAX(xmax, bpi->x);
		ymax = MAX(ymax, bpi->y);
	}

	// this is for the boundary ghost particles.
	char *pp_raw = (char*)VORORK4_TBPP(simpar);
	for(i=0;i<mp;i++){
		treevorork4particletype *ppi = (treevorork4particletype*)(pp_raw + i*p_size);
		ptl[np+i].x = ppi->x;
		ptl[np+i].y = ppi->y;
		ptl[np+i].mass = ppi->mass; /* in this case mass */
		ptl[np+i].sibling = ptl + np+i+1;
		ptl[np+i].type = TYPE_PTL;
		ptl[np+i].indx = np+i;
	}
	// terminate the particle sibling pointer
	ptl[np+mp-1].sibling = NULL;
	// tree node has a pointer (daughter) linked to the first particle.
	tree->daughter = ptl;
	// total number of particles linked to the tree node is (np+mp).
	tree->Nparticle = np+mp;

	Make_GNN_Tree(tree, nnode, ex2d_idivision, ex2d_findCentroid,
			ex2d_findCellSize, RECURSIVE);

	// back to the local-domain particles
	bp_raw = (char*)VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		bpi->w2ceil = find_GNearest(ptl+i,  tree, nearest2dOpen, ex2d_dist);
		if(gfs_dynw2_active){
			/* GFS_DYN_W2: W is a state variable, no clamp */
		} else if(GAS_Kappa(simpar) == 0)
			bpi->w2 = 0;
		else if(GAS_Kappa(simpar) > 0)
			bpi->w2 = MIN(bpi->w2, bpi->w2ceil);
	}

	my_free(ptl);
	my_free(tree);
	my_free(VORORK4_TBPP(simpar));
	if(0){
		postype mindpq,maxdpq;
		mindpq = 1.e20;
		maxdpq = -1.e20;
		for(i=0;i<np;i++){
			treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
			mindpq = MIN(mindpq, bpi->w2ceil);
			maxdpq = MAX(maxdpq, bpi->w2ceil);
		}
		DEBUGPRINT("P%d passed the finding of dpq: min/max= %g %g\n",MYID(simpar), mindpq,maxdpq);
	}
}

/* Build OST tree for GPU NN search.  Same as buildTree2D except it does
   NOT run find_GNearest (the GPU will compute w2ceil instead).  Returns
   tree, ptl, total node count, and the allocated tree-slot capacity.
   Caller frees tree_out, ptl_out, and VORORK4_TBPP. */
void buildTree2D_for_GPU(SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		TStruct **tree_out, TPtlStruct **ptl_out,
		int *nptl_out, int *max_tree_slots_out){
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;

	int mp;
	{
		postype cellsize = HydroGridSize(simpar);
		paddingAllTreeParticles(simpar, cellsize);
		mp = VORO_NPAD(simpar);
	}

	bp_raw = (char*)VORORK4_TBP(simpar);

	TPtlStruct *ptl = (TPtlStruct*)my_malloc(sizeof(TPtlStruct)*(np+mp));
	int nnode = np+mp;
	int max_tree_slots = nnode*2;
	TStruct *tree = (TStruct *)my_malloc(sizeof(TStruct)*max_tree_slots);

	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		ptl[i].x = bpi->x;
		ptl[i].y = bpi->y;
		ptl[i].mass = bpi->mass;
		ptl[i].sibling = ptl + i+1;
		ptl[i].type = TYPE_PTL;
		ptl[i].indx = i;
		ptl[i].bp = (linkedlisttype*)bpi;
	}

	char *pp_raw = (char*)VORORK4_TBPP(simpar);
	for(i=0;i<mp;i++){
		treevorork4particletype *ppi = (treevorork4particletype*)(pp_raw + i*p_size);
		ptl[np+i].x = ppi->x;
		ptl[np+i].y = ppi->y;
		ptl[np+i].mass = ppi->mass;
		ptl[np+i].sibling = ptl + np+i+1;
		ptl[np+i].type = TYPE_PTL;
		ptl[np+i].indx = np+i;
		ptl[np+i].bp = (linkedlisttype*)ppi;
	}
	ptl[np+mp-1].sibling = NULL;
	tree->daughter = ptl;
	tree->Nparticle = np+mp;

	Make_GNN_Tree(tree, nnode, ex2d_idivision, ex2d_findCentroid,
			ex2d_findCellSize, RECURSIVE);

	*tree_out = tree;
	*ptl_out = ptl;
	*nptl_out = np + mp;
	*max_tree_slots_out = max_tree_slots;
}

/* Build k-d tree for k-NN search. Tree, ptl, and padding are kept alive
   for the caller (updateDen_kNN + getAcc_kNN) to reuse.
   Caller is responsible for freeing tree_out, ptl_out, and VORORK4_TBPP. */
void buildTree2D(SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		int (*skipBP)(treevorork4particletype *),
		TStruct **tree_out, TPtlStruct **ptl_out, int *nptl_out){
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;

	int mp;
	{
		postype cellsize = HydroGridSize(simpar);
		paddingAllTreeParticles(simpar, cellsize);
		mp = VORO_NPAD(simpar);
	}

	DEBUGPRINT("P%d buildTree2D_kNN: after padding np=%d mp=%d\n",
		MYID(simpar), np, mp);

	/* Refresh after padding (may realloc) */
	bp_raw = (char*)VORORK4_TBP(simpar);

	TPtlStruct *ptl = (TPtlStruct*)my_malloc(sizeof(TPtlStruct)*(np+mp));
	int nnode = np+mp;
	TStruct *tree = (TStruct *)my_malloc(sizeof(TStruct)*nnode*2);

	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		ptl[i].x = bpi->x;
		ptl[i].y = bpi->y;
		ptl[i].mass = bpi->mass;
		ptl[i].sibling = ptl + i+1;
		ptl[i].type = TYPE_PTL;
		ptl[i].indx = i;
		ptl[i].bp = (linkedlisttype*)bpi;
	}

	/* Boundary ghost particles */
	char *pp_raw = (char*)VORORK4_TBPP(simpar);
	for(i=0;i<mp;i++){
		treevorork4particletype *ppi = (treevorork4particletype*)(pp_raw + i*p_size);
		ptl[np+i].x = ppi->x;
		ptl[np+i].y = ppi->y;
		ptl[np+i].mass = ppi->mass;
		ptl[np+i].sibling = ptl + np+i+1;
		ptl[np+i].type = TYPE_PTL;
		ptl[np+i].indx = np+i;
		ptl[np+i].bp = (linkedlisttype*)ppi; /* back-reference to padding particle */
	}
	ptl[np+mp-1].sibling = NULL;
	tree->daughter = ptl;
	tree->Nparticle = np+mp;

	Make_GNN_Tree(tree, nnode, ex2d_idivision, ex2d_findCentroid,
			ex2d_findCellSize, RECURSIVE);

	/* Compute w2ceil for local particles */
	bp_raw = (char*)VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(skipBP && skipBP(bpi)) continue;
		bpi->w2ceil = find_GNearest(ptl+i, tree, nearest2dOpen, ex2d_dist);
		if(GAS_Kappa(simpar) >= 0)
			bpi->w2 = MIN(bpi->w2, bpi->w2ceil);
	}

	*tree_out = tree;
	*ptl_out = ptl;
	*nptl_out = np + mp;
}

/* k-NN search around a single query point.
   Returns Voro2D_point neighbor array (malloc'd) and count.
   maxr is set to the distance of the K-th neighbor. */
int searchKNN2D(TPtlStruct *query, int K, TStruct *tree,
		Voro2D_point *neighbors, PosType *maxr){
	void *bpneighbor[MAX_NUM_NEAR];
	int nfound;

	nfound = find_GNear(query, K, tree, maxr, bpneighbor,
			near2dOpen_kNN, ex2d_dist, insGnear);

	/* Debug: if maxr=0, do a manual tree traversal with counters */
	{
		static int dbg_maxr0 = 0;
		if(*maxr < 1e-10 && nfound >= K && dbg_maxr0 < 1){
			dbg_maxr0++;
			fprintf(stderr, "searchKNN2D maxr=0: query=(%g,%g) K=%d nfound=%d maxr=%g\n",
				query->x, query->y, K, nfound, *maxr);
			/* Manual traversal mimicking find_GNear */
			int n_tree=0, n_ptl=0, n_open=0, n_skip=0, n_insert=0;
			int n_dist0=0, n_same_ptr=0;
			void *dbg_ptr = (void*)tree;
			PosType dbg_maxdist2 = 1.E23, dbg_maxdist = 1.E23;
			int dbg_npneigh = 0;
			void *first_ptl_ptr = NULL;
			while(dbg_ptr != NULL){
				if(((TYPE*)dbg_ptr)->type == TYPE_TREE){
					n_tree++;
					/* Always open (same as near2dOpen_kNN with nodesize=3e10) */
					int open_res = near2dOpen_kNN(query, (TStruct*)dbg_ptr,
						dbg_npneigh, dbg_maxdist, K);
					if(open_res == YES){
						n_open++;
						dbg_ptr = (void*)(((TStruct*)dbg_ptr)->daughter);
					} else {
						n_skip++;
						dbg_ptr = (void*)(((TStruct*)dbg_ptr)->sibling);
					}
				} else {
					n_ptl++;
					PosType d2 = ex2d_dist(query, dbg_ptr);
					if(d2 < 1e-20) n_dist0++;
					if(dbg_ptr == (void*)query) n_same_ptr++;
					if(first_ptl_ptr == NULL) first_ptl_ptr = dbg_ptr;
					/* Simulate insertion logic */
					if(dbg_npneigh < K || d2 < dbg_maxdist2){
						n_insert++;
						dbg_npneigh++;
						if(dbg_npneigh > K) dbg_npneigh = K;
						/* Track worst case maxdist2 */
						if(d2 > 0 && d2 < dbg_maxdist2) dbg_maxdist2 = d2;
						if(d2 == 0 && dbg_npneigh == 1) dbg_maxdist2 = 0;
					}
					dbg_maxdist = sqrt(dbg_maxdist2);
					dbg_ptr = (void*)(((TPtlStruct*)dbg_ptr)->sibling);
				}
				if(n_ptl + n_tree > 50000) {
					fprintf(stderr, "  ABORT: too many visits\n");
					break;
				}
			}
			fprintf(stderr, "  Manual traversal: tree_nodes=%d ptl_nodes=%d opens=%d skips=%d\n",
				n_tree, n_ptl, n_open, n_skip);
			fprintf(stderr, "  inserts=%d dist0=%d same_ptr_as_query=%d first_ptl=%p query=%p\n",
				n_insert, n_dist0, n_same_ptr, first_ptl_ptr, (void*)query);
			/* Print first few bpneighbor from actual find_GNear */
			int di;
			for(di=0;di<3 && di<nfound;di++){
				TPtlStruct *nb2 = (TPtlStruct*)bpneighbor[di];
				fprintf(stderr, "  bpneigh[%d]: pos=(%g,%g) bp=%p\n",
					di, nb2->x, nb2->y, (void*)nb2);
			}
		}
	}

	int i;
	for(i=0;i<nfound;i++){
		TPtlStruct *nb = (TPtlStruct*)bpneighbor[i];
		treevorork4particletype *tt = (treevorork4particletype*)(nb->bp);
		neighbors[i].x = tt->x;
		neighbors[i].y = tt->y;
		neighbors[i].indx = PINDX(tt);
		neighbors[i].csound = tt->csound;
		neighbors[i].pressure = tt->pressure;
		neighbors[i].w2 = tt->w2;
		neighbors[i].bp = (void*)tt;
		neighbors[i].u4if.indx = MAX_INDEX;
	}
	return nfound;
}


void det3d_dpqRK4(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype)
		){
    treevorork4particletype *bp = VORORK4_TBP(simpar);
    int np = VORO_NP(simpar);

	{
		postype cellsize = HydroGridSize(simpar);
    	paddingAllTreeParticles(simpar, cellsize);

	}
	int mp = VORO_NPAD(simpar);

    TPtlStruct *ptl = (TPtlStruct*)my_malloc(sizeof(TPtlStruct)*(np+mp));
    int nnode = np+mp;
    TStruct *tree = (TStruct *)my_malloc(sizeof(TStruct)*nnode*2);
    int i;

    for(i=0;i<np;i++){
        ptl[i].x = bp[i].x;
        ptl[i].y = bp[i].y;
        ptl[i].z = bp[i].z;
		ptl[i].mass = bp[i].mass;
        ptl[i].sibling = ptl + i+1;
        ptl[i].type = TYPE_PTL;
        ptl[i].indx = i;
    }

	bp = VORORK4_TBPP(simpar);
	for(i=0;i<mp;i++){
		ptl[np+i].x = bp[i].x;
		ptl[np+i].y = bp[i].y;
		ptl[np+i].z = bp[i].z;
		ptl[np+i].mass = bp[i].mass; /* in this case mass */
		ptl[np+i].sibling = ptl + np+i+1;
		ptl[np+i].type = TYPE_PTL;
		ptl[np+i].indx = np+i;
	}
	ptl[np+mp-1].sibling = NULL;
    tree->daughter = ptl;
    tree->Nparticle = np+mp;

    Make_GNN_Tree(tree, nnode, ex3d_idivision, ex3d_findCentroid,
            ex3d_findCellSize, RECURSIVE);

	// back to the local-domain particles
	bp = VORORK4_TBP(simpar);

#ifdef _OPENMP
#pragma omp parallel for
#endif
    for(i=0;i<np;i++){
        bp[i].w2ceil = find_GNearest(ptl+i,  tree, nearest3dOpen, ex3d_dist);
    }
    my_free(ptl);
    my_free(tree);
	my_free(VORORK4_TBPP(simpar));
}

Voro2D_point *searchCellRk4Neighbors2D(
		SimParameters *simpar,
        int ix, 
		int iy, 
		int *nneigh
		){
    int i,j,k;
    int np,mp;
    Voro2D_point *neigh;
    int mx,my;
    mx = BASICCELL_MX(simpar);
    my = BASICCELL_MY(simpar);
    CellType *cells = VORO_BASICCELL(simpar);
    float Lx = KH_SIMBOX(simpar).x.max - KH_SIMBOX(simpar).x.min;
    float Ly = KH_SIMBOX(simpar).y.max - KH_SIMBOX(simpar).y.min;

    np = 0;
    for(j=iy-1;j<=iy+1;j++){
		if(j<0 || j >= my) continue;
        for(i=ix-1;i<=ix+1;i++){
			if(i<0 || i >= mx) continue;
            np += cells[i+mx*j].nmem;
        }
    }
	// twice the size for the boundary conditions
    neigh = (Voro2D_point*)malloc(sizeof(Voro2D_point)*np);
    np = 0;
    for(j=iy-1;j<=iy+1;j++){
		if( j<0 || j >= my) continue;
        for(i=ix-1;i<=ix+1;i++){
			if(i<0 || i >= mx) continue;
            struct linkedlisttype *tmp = cells[i+mx*j].link;
            while(tmp){
                treevorork4particletype *tt = (treevorork4particletype*)tmp;
                neigh[np].x = tt->x;
                neigh[np].y = tt->y;
                neigh[np].indx = PINDX(tt);
                neigh[np].csound = tt->csound;
                neigh[np].pressure = tt->pressure;
                neigh[np].w2 = tt->w2;
                neigh[np].bp = (void*)tt;
                neigh[np].u4if = tt->u4if;
                np++;
                tmp = tmp->next;
            }

        }
    }
    *nneigh = np;
    neigh = realloc(neigh,sizeof(treevorork4particletype)*np);
    return neigh;
}

/* ================================================================
 *  Adaptive neighbor search helpers (Fix B, May 2026)
 *
 *  Root-cause fix for SIGSEGV in M(n,m) face-stencil macros
 *  (VoroStressRK4_Pressure2D etc.).  The macros dereference
 *      neighwork[tmp->upperlink->upperrelated].bp
 *      neighwork[tmp->lowerrelated].bp
 *  When Voro2D_FindVC leaves a corner with negative upperrelated
 *  (= sentinel from Voro2D_InitializeCorner that was never replaced
 *  by a real candidate during cell construction), the dereference
 *  underflows the array and crashes.
 *
 *  The sentinel survives when no candidate particle exists in that
 *  direction within the search radius.  In Sedov-like radial outflow,
 *  particles ahead of the shock front move beyond the fixed 3x3
 *  basic-cell stencil (search reach ~1.5 * basic_cellsize), leaving
 *  the angular sector empty.
 *
 *  Fix: detect surviving negative-relation corners post-FindVC and
 *  retry with progressively larger candidate stencils (R=2 -> 5x5,
 *  R=3 -> 7x7, R=4 -> 9x9) until cell closes or R_MAX is reached.
 * ================================================================ */

/* Radius-aware variant of searchCellRk4Neighbors2D.  R=1 reproduces
 * the original 3x3 stencil exactly. */
Voro2D_point *searchCellRk4Neighbors2D_R(
        SimParameters *simpar, int ix, int iy, int R, int *nneigh){
    int i,j,np;
    Voro2D_point *neigh;
    int mx = BASICCELL_MX(simpar);
    int my = BASICCELL_MY(simpar);
    CellType *cells = VORO_BASICCELL(simpar);

    np = 0;
    for(j=iy-R;j<=iy+R;j++){
        if(j<0 || j>=my) continue;
        for(i=ix-R;i<=ix+R;i++){
            if(i<0 || i>=mx) continue;
            np += cells[i+mx*j].nmem;
        }
    }
    if(np == 0){ *nneigh = 0; return NULL; }
    neigh = (Voro2D_point*)malloc(sizeof(Voro2D_point)*np);
    np = 0;
    for(j=iy-R;j<=iy+R;j++){
        if(j<0 || j>=my) continue;
        for(i=ix-R;i<=ix+R;i++){
            if(i<0 || i>=mx) continue;
            struct linkedlisttype *tmp = cells[i+mx*j].link;
            while(tmp){
                treevorork4particletype *tt = (treevorork4particletype*)tmp;
                neigh[np].x = tt->x;
                neigh[np].y = tt->y;
                neigh[np].indx = PINDX(tt);
                neigh[np].csound = tt->csound;
                neigh[np].pressure = tt->pressure;
                neigh[np].w2 = tt->w2;
                neigh[np].bp = (void*)tt;
                neigh[np].u4if = tt->u4if;
                np++;
                tmp = tmp->next;
            }
        }
    }
    *nneigh = np;
    return neigh;
}

/* Returns 1 if any active corner has a negative upperrelated or
 * lowerrelated index — i.e., FindVC left a sentinel uncut in some
 * angular direction.  Returns 0 if all relations are valid. */
int Voro2D_HasUnassignedCorner(Voro2D_Corner *vc, int ip){
    int i;
    for(i=0;i<ip;i++){
        if(vc[i].status == Active){
            if(vc[i].upperrelated < 0 || vc[i].lowerrelated < 0) return 1;
        }
    }
    return 0;
}

treevorork4particletype *findCellRk4BP2D(SimParameters *simpar, int ix, int iy, int *mp){
    int i,j,k;
    int np;
    treevorork4particletype *res;
    int mx,my;
    mx = BASICCELL_MX(simpar);
    my = BASICCELL_MY(simpar);
    CellType *cells = VORO_BASICCELL(simpar);

    np = cells[ix+mx*iy].nmem;
	// twice the size for the boundary conditions
    res = (treevorork4particletype*)malloc(sizeof(treevorork4particletype)*np);
    np = 0;
    int ipixel = ix+mx*iy;
    struct linkedlisttype *tmp = cells[ipixel].link;
    while(tmp){
        if(!IS_FLAG_ON(tmp,BoundaryGhostflag)){
            treevorork4particletype *tt = (treevorork4particletype*)tmp;
            {
                res[np] = *tt;
                res[np].bp = tt;
                np++;
            }
        }
        tmp = tmp->next;
    }
    *mp = np;
    res = realloc(res,sizeof(treevorork4particletype)*np);
    return res;
}

/*
void new_mkLinkedList2D_rt(
		SimParameters *simpar, 
		postype cellsize, 
		postype xmin, 
		postype ymin,
		postype xmax, 
		postype ymax, 
		void (*paddingTreeAllParticle)(SimParameters *, postype)
		){ 
	treevorork4particletype *bp = VORORK4_TBP(simpar); 
	int np = VORO_NP(simpar);
    int i,j,k;
    int mx,my;
	postype Gamma = GAS_GAMMA(simpar);
	postype Ly = SIMBOX(simpar).y.max;

    mx = BASICCELL_MX(simpar);
    my = BASICCELL_MY(simpar);

	CellType *cells = VORO_BASICCELL(simpar); 

	for(i=0;i<mx*my;i++) {
        cells[i].link = NULL;
        cells[i].nmem = 0;
    }
	for(i=0;i<VORO_NP(simpar);i++){
        int ix,iy;
        ix = ((bp[i].x-xmin)/cellsize);
        iy = ((bp[i].y-ymin)/cellsize);
        int index = ix+mx*iy;
        if(index >=mx*my || index <0){
            DEBUGPRINT("error detected: %d : %d %d : %g %g %g %g\n",
                    index, mx,my, bp[i].x, bp[i].y, xmin,ymin);
            continue;
        }
        struct linkedlisttype *tmp = cells[index].link;
        cells[index].link = (struct linkedlisttype*)(bp+i);
        cells[index].nmem ++;
        bp[i].next = tmp;
    }
	// now for the particle padding from other ranks
    paddingTreeAllParticle(simpar, cellsize);

	{
	    treevorork4particletype *bpp = VORORK4_TBPP(simpar); 
		for(i=0;i<VORO_NPAD(simpar);i++){ 
			int ix,iy; 
			ix = ((bpp[i].x-xmin)/cellsize); 
			iy = ((bpp[i].y-ymin)/cellsize); 
			int index = ix+mx*iy; 
			struct linkedlisttype *tmp = cells[index].link; 
			cells[index].link = (struct linkedlisttype*)(bpp+i); 
			cells[index].nmem ++; 
			bpp[i].next = tmp; 
		}
	}



	{
		postype rho1 = RT_DEN1(simpar);
		postype rho2 = RT_DEN2(simpar);
		postype deltay = RT_Deltay(simpar);
		postype ycen = 0.5*Ly;
		postype getDen(postype , postype , postype , postype ,postype );
		int ny = NY(simpar);
		treevorork4particletype *bpp = VORORK4_TBPP(simpar);
		postype dy = Ly/(postype)ny;
//		DEBUGPRINT("P%d has %g %g deltay= %g pcenter = %g\n", MYID(simpar), rho1, rho2, deltay, RT_Phalf(simpar));
		// top pressure
		postype pup = RT_Phalf(simpar);
		for(j=ny/2+1;j<ny+1;j++){
			postype y = (postype)(j+0.5)*Ly/(postype)ny; 
			postype rho = getDen(rho1, rho2, deltay, ycen, y); 
			postype dr = dy;
			pup += GAS_ACCY(simpar) * rho * dr;
		}
		for(i=0;i<VORO_NPAD(simpar);i++){
			postype getDen(postype , postype , postype , postype ,postype );
			if(bpp[i].y >= Ly) {
				bpp[i].den = getDen(rho1, rho2, deltay, ycen, bpp[i].y);
				postype rho = getDen(rho1, rho2, deltay, ycen, 0.5*(bpp[i].y+Ly));
				postype dr = (bpp[i].y- Ly);
				bpp[i].pressure = pup + GAS_ACCY(simpar)* rho * dr;
				bpp[i].ie = bpp[i].pressure*bpp[i].volume/(Gamma-1);
        		bpp[i].csound = sqrt(Gamma*bpp[i].pressure/bpp[i].den);
		        if(GAS_Kappa(simpar) <0) { 
					bpp[i].w2 = -GAS_Kappa(simpar);
		        }
	       		else if (GAS_Kappa(simpar) >0){ 
					bpp[i].w2 = getw2forHydroParticle(simpar,(bpp+i));
        		}
				bpp[i].w2old = bpp[i].w2; // static boundary conditions.
				bpp[i].vx = bpp[i].vy = 0;
			}
		}
		// bottom pressure
		postype pbottom = RT_Phalf(simpar);
		for(j=ny/2-1;j>=0;j--){
			postype y = (postype)(j+0.5)*Ly/(postype)ny;
			postype rho = getDen(rho1,rho2, deltay,ycen,y);
			postype dr = -dy;
			pbottom += GAS_ACCY(simpar)*rho*dr;
		}
		for(i=0;i<VORO_NPAD(simpar);i++){
			postype getDen(postype , postype , postype , postype ,postype );
			if(bpp[i].y < 0) {
				bpp[i].den = getDen(rho1, rho2, deltay, ycen, bpp[i].y);
				postype rho = getDen(rho1, rho2, deltay, ycen, bpp[i].y*0.5);
				postype dr = bpp[i].y;
				bpp[i].pressure =  pbottom +  GAS_ACCY(simpar)* rho * dr;
				bpp[i].ie = bpp[i].pressure*bpp[i].volume/(Gamma-1);
        		bpp[i].csound = sqrt(Gamma*bpp[i].pressure/bpp[i].den);
		        if(GAS_Kappa(simpar) <0) { 
					bpp[i].w2 = -GAS_Kappa(simpar);
		        }
	       		else if (GAS_Kappa(simpar) >0){ 
					bpp[i].w2 = getw2forHydroParticle(simpar,(bpp+i)); 
        		}
				bpp[i].w2old = bpp[i].w2;// static boundary conditions
				bpp[i].vx = bpp[i].vy = 0;
			}
		}
	}
}
*/

/* RT padding ownership is rebuilt together with the mirror list. Keep the
 * MAX_INDEX ghost sentinel: CUDA geometry uses it to identify wall faces. */
#include "../gfs_material_rt_owner.h"
static GfsMaterialRtOwner *gfs_material_rt_owners;
static int gfs_material_rt_owners_count;
static size_t gfs_material_rt_owners_capacity;
const GfsMaterialRtOwner *gfs_material_rt_owner_map(int *count){
 if(count)*count=gfs_material_rt_owners_count;return gfs_material_rt_owners;
}
static void gfs_material_rt_owner_reserve(SimParameters *s,size_t count){
 if(count<=gfs_material_rt_owners_capacity)return;
 void *q=realloc(gfs_material_rt_owners,count*sizeof(*gfs_material_rt_owners));
 if(!q)MPI_Abort(MPI_COMM(s),99);
 gfs_material_rt_owners=q;gfs_material_rt_owners_capacity=count;
}
void mkLinkedList2D_rt(
		SimParameters *simpar,
		postype cellsize,
		postype xmin,
		postype ymin,
		postype xmax,
		postype ymax,
		void (*paddingTreeAllParticle)(SimParameters *, postype)
		){
	/* p_size: actual byte size per particle (handles treevorostressrk4particletype
	   when av_mode >= 1, where n_size is overridden in RunRT) */
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
    int i,j,k;
    int mx,my;
	postype Gamma = GAS_GAMMA(simpar);
	postype Ly = SIMBOX(simpar).y.max;
    const char *rt_material_boundary=getenv("GFS_MATERIAL_RT_NATIVE");
    if(rt_material_boundary&&!strcmp(rt_material_boundary,"1"))Ly=Ymax_HydroExam(simpar);
    /* Reflect through the same halo width as the local geometry grid.
     * Periodic/MPI padding already expands its own callback width. */
    postype mirror_width=(rt_material_boundary&&!strcmp(rt_material_boundary,"1"))
        ?gfs_kepler_halo_width(cellsize):cellsize;
	postype rho1 = RT_DEN1(simpar), rho2 = RT_DEN2(simpar);
	postype deltay = RT_Deltay(simpar);
	postype ycen = 0.5*Ly;

    mx = BASICCELL_MX(simpar);
    my = BASICCELL_MY(simpar);

	CellType *cells = VORO_BASICCELL(simpar);

	for(i=0;i<mx*my;i++) {
        cells[i].link = NULL;
        cells[i].nmem = 0;
    }
	/* Build linked list for local particles (stride-aware) */
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
        int ix,iy;
        ix = ((bpi->x-xmin)/cellsize);
        iy = ((bpi->y-ymin)/cellsize);
        int index = ix+mx*iy;
        if(index >=mx*my || index <0){
            DEBUGPRINT("error detected: %d : %d %d : %g %g %g %g\n",
                    index, mx,my, bpi->x, bpi->y, xmin,ymin);
            continue;
        }
        struct linkedlisttype *tmp = cells[index].link;
        cells[index].link = (struct linkedlisttype*)bpi;
        cells[index].nmem ++;
        bpi->next = tmp;
    }
	// now for the particle padding from other ranks
    paddingTreeAllParticle(simpar, cellsize);
    const char *material_owner_env=getenv("GFS_MATERIAL_EVOLVE");
    const char *material_trace_env=getenv("GFS_MATERIAL_TRACE_PROBE");
    int material_owners=(material_owner_env&&!strcmp(material_owner_env,"1"))||
        (material_trace_env&&!strcmp(material_trace_env,"1"));
    gfs_material_rt_owners_count=0;
    if(material_owners){
        gfs_material_rt_owner_reserve(simpar,VORO_NPAD(simpar));
        for(int k=0;k<VORO_NPAD(simpar);k++){
            treevorork4particletype *a=(void*)((char*)VORORK4_TBPP(simpar)+k*p_size);
            if(PINDX(a)==MAX_INDEX)MPI_Abort(MPI_COMM(simpar),99);
            gfs_material_rt_owners[k]=(GfsMaterialRtOwner){(long long)PINDX(a),0};
        }
    }


	postype getRT_Den(postype , postype , postype , postype ,postype );
	int ny = NY(simpar);

	/* Top wall mirror (y = Ly): compact padding, create mirrors
	   Stride-aware version of the original algorithm. */
	if(Ymax_HydroExam(simpar) >= (Ly - EPS)){
		char *bpp_raw = (char*)VORORK4_TBPP(simpar);
		int mpad = 0;
		for(i=0;i<VORO_NPAD(simpar);i++){
			treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
			if(bppi->y < Ly) {
				if(mpad != i) memcpy(bpp_raw + mpad*p_size, bpp_raw + i*p_size, p_size);
                if(material_owners)gfs_material_rt_owners[mpad]=gfs_material_rt_owners[i];
				mpad ++;
			}
		}
		int nmirror = 0;
		for(i=0;i<np;i++){
			treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
			if((Ly-bpi->y) < mirror_width) nmirror++;
		}
		for(i=0;i<mpad;i++){
			treevorork4particletype *bppi = (treevorork4particletype*)((char*)VORORK4_TBPP(simpar) + i*p_size);
			if((Ly-bppi->y) < mirror_width) nmirror++;
		}
		if(VORO_NPAD(simpar) != (mpad+nmirror)) {
			VORORK4_TBPP(simpar) = (treevorork4particletype *)
					realloc(VORORK4_TBPP(simpar), p_size*(mpad+nmirror));
		}
		if(material_owners)gfs_material_rt_owner_reserve(simpar,mpad+nmirror);
		bpp_raw = (char*)VORORK4_TBPP(simpar);
		char *cursor = bpp_raw + mpad*p_size;
		for(i=0;i<np;i++){
			treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
			if((Ly-bpi->y) < mirror_width) {
				memcpy(cursor, bpi, p_size);
                if(material_owners)gfs_material_rt_owners[(cursor-bpp_raw)/p_size]=
                    (GfsMaterialRtOwner){(long long)PINDX(bpi),1};
				treevorork4particletype *gp = (treevorork4particletype*)cursor;
				postype dy = 2*(Ly-bpi->y);
				gp->u4if.indx = MAX_INDEX;
				gp->y += dy;
				gp->vy = -bpi->vy;
				gp->den = getRT_Den(rho1, rho2, deltay, ycen, gp->y);
				gp->pressure += GAS_ACCY(simpar)* getRT_Den(rho1,rho2,deltay,ycen,Ly) * dy;
				gp->ie = gp->pressure*gp->volume/(Gamma-1);
#ifdef GFS_WEIGHT_DYNAMICS
                const char *material=getenv("GFS_MATERIAL_EVOLVE");
                if(material&&!strcmp(material,"1")){
                    if(p_size!=sizeof(treevorostressrk4particletype)||
                       !gfs_material_ghost_thermo_sync((void*)gp,Gamma)){
                        fprintf(stderr,"[MATERIAL_RT_GHOST] invalid native boundary state\n");
                        MPI_Abort(MPI_COMM(simpar),99);
                    }
                }
#endif
				CLEAR_FLAG(gp);
				SET_FLAG(gp,BoundaryGhostflag);
				SET_FLAG(gp,VOROflag);
				cursor += p_size;
			}
		}
		for(i=0;i<mpad;i++){
			treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
			if((Ly-bppi->y) < mirror_width) {
				memcpy(cursor, bppi, p_size);
                if(material_owners){
                    GfsMaterialRtOwner owner=gfs_material_rt_owners[i];owner.reflected_y^=1;
                    gfs_material_rt_owners[(cursor-bpp_raw)/p_size]=owner;
                }
				treevorork4particletype *gp = (treevorork4particletype*)cursor;
				postype dy = 2*(Ly-bppi->y);
				gp->u4if.indx = MAX_INDEX;
				gp->y += dy;
				gp->vy = -bppi->vy;
				gp->den = getRT_Den(rho1, rho2, deltay, ycen, gp->y);
				gp->pressure += GAS_ACCY(simpar)* getRT_Den(rho1,rho2,deltay,ycen,Ly) * dy;
				gp->ie = gp->pressure*gp->volume/(Gamma-1);
#ifdef GFS_WEIGHT_DYNAMICS
                const char *material=getenv("GFS_MATERIAL_EVOLVE");
                if(material&&!strcmp(material,"1")){
                    if(p_size!=sizeof(treevorostressrk4particletype)||
                       !gfs_material_ghost_thermo_sync((void*)gp,Gamma)){
                        fprintf(stderr,"[MATERIAL_RT_GHOST] invalid native boundary state\n");
                        MPI_Abort(MPI_COMM(simpar),99);
                    }
                }
#endif
				CLEAR_FLAG(gp);
				SET_FLAG(gp,BoundaryGhostflag);
				SET_FLAG(gp,VOROflag);
				cursor += p_size;
			}
		}
		VORO_NPAD(simpar) = mpad + nmirror;
	}
	/* Bottom wall mirror (y = 0) */
	if(Ymin_HydroExam(simpar)< EPS)
	{
		char *bpp_raw = (char*)VORORK4_TBPP(simpar);
		int mpad = 0;
		for(i=0;i<VORO_NPAD(simpar);i++){
			treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
			if(bppi->y >= 0.) {
				if(mpad != i) memcpy(bpp_raw + mpad*p_size, bpp_raw + i*p_size, p_size);
                if(material_owners)gfs_material_rt_owners[mpad]=gfs_material_rt_owners[i];
				mpad ++;
			}
		}
		int nmirror = 0;
		for(i=0;i<np;i++){
			treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
			if(bpi->y <= mirror_width) nmirror++;
		}
		for(i=0;i<mpad;i++){
			treevorork4particletype *bppi = (treevorork4particletype*)((char*)VORORK4_TBPP(simpar) + i*p_size);
			if(bppi->y <= mirror_width) nmirror++;
		}
		if(VORO_NPAD(simpar) != (mpad+nmirror)) {
			VORORK4_TBPP(simpar) = (treevorork4particletype *) realloc(VORORK4_TBPP(simpar),
						p_size*(mpad+nmirror));
		}
		if(material_owners)gfs_material_rt_owner_reserve(simpar,mpad+nmirror);
		bpp_raw = (char*)VORORK4_TBPP(simpar);
		char *cursor = bpp_raw + mpad*p_size;
		for(i=0;i<np;i++){
			treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
			if(bpi->y <= mirror_width) {
				memcpy(cursor, bpi, p_size);
                if(material_owners)gfs_material_rt_owners[(cursor-bpp_raw)/p_size]=
                    (GfsMaterialRtOwner){(long long)PINDX(bpi),1};
				treevorork4particletype *gp = (treevorork4particletype*)cursor;
				gp->u4if.indx = MAX_INDEX;
				postype dy = -bpi->y;
				gp->y = dy;
				gp->vy = -bpi->vy;
				gp->den = getRT_Den(rho1, rho2, deltay, ycen, gp->y);
				gp->pressure -= GAS_ACCY(simpar)* getRT_Den(rho1,rho2,deltay,ycen,0.) * 2*(-dy);
				gp->ie = gp->pressure*gp->volume/(Gamma-1);
#ifdef GFS_WEIGHT_DYNAMICS
                const char *material=getenv("GFS_MATERIAL_EVOLVE");
                if(material&&!strcmp(material,"1")){
                    if(p_size!=sizeof(treevorostressrk4particletype)||
                       !gfs_material_ghost_thermo_sync((void*)gp,Gamma)){
                        fprintf(stderr,"[MATERIAL_RT_GHOST] invalid native boundary state\n");
                        MPI_Abort(MPI_COMM(simpar),99);
                    }
                }
#endif
				CLEAR_FLAG(gp);
				SET_FLAG(gp,BoundaryGhostflag);
				SET_FLAG(gp,VOROflag);
				cursor += p_size;
			}
		}
		for(i=0;i<mpad;i++){
			treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
			if(bppi->y <= mirror_width) {
				memcpy(cursor, bppi, p_size);
                if(material_owners){
                    GfsMaterialRtOwner owner=gfs_material_rt_owners[i];owner.reflected_y^=1;
                    gfs_material_rt_owners[(cursor-bpp_raw)/p_size]=owner;
                }
				treevorork4particletype *gp = (treevorork4particletype*)cursor;
				gp->u4if.indx = MAX_INDEX;
				postype dy = -bppi->y;
				gp->y = dy;
				gp->vy = -bppi->vy;
				gp->den = getRT_Den(rho1, rho2, deltay, ycen, gp->y);
				gp->pressure -= GAS_ACCY(simpar)* getRT_Den(rho1,rho2,deltay,ycen,0.) * 2*(-dy);
				gp->ie = gp->pressure*gp->volume/(Gamma-1);
#ifdef GFS_WEIGHT_DYNAMICS
                const char *material=getenv("GFS_MATERIAL_EVOLVE");
                if(material&&!strcmp(material,"1")){
                    if(p_size!=sizeof(treevorostressrk4particletype)||
                       !gfs_material_ghost_thermo_sync((void*)gp,Gamma)){
                        fprintf(stderr,"[MATERIAL_RT_GHOST] invalid native boundary state\n");
                        MPI_Abort(MPI_COMM(simpar),99);
                    }
                }
#endif
				CLEAR_FLAG(gp);
				SET_FLAG(gp,BoundaryGhostflag);
				SET_FLAG(gp,VOROflag);
				cursor += p_size;
			}
		}
		VORO_NPAD(simpar) = mpad + nmirror;
	}
	if(material_owners)gfs_material_rt_owners_count=VORO_NPAD(simpar);
    /* Insert padding + mirror particles into linked list (stride-aware) */
	{
		char *bpp_raw = (char*)VORORK4_TBPP(simpar);
		for(i=0;i<VORO_NPAD(simpar);i++){
			treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
			int ix,iy;
			ix = ((bppi->x-xmin)/cellsize);
			iy = ((bppi->y-ymin)/cellsize);
			int index = ix+mx*iy;
			struct linkedlisttype *tmp = cells[index].link;
			cells[index].link = (struct linkedlisttype*)bppi;
			cells[index].nmem ++;
			bppi->next = tmp;
		}
	}
}

/* ================================================================
 * mkLinkedList2D_sod:
 *   Reflecting walls at x=0 and x=Lx, periodic in y.  Used by the
 *   IC_SOD2D test so that periodic x-wraparound does not pollute
 *   the analysis region.  After calling paddingTreeAllParticle
 *   (fully periodic), x-wraparound padding particles (those with
 *   x outside the physical box) are compacted out and replaced by
 *   wall-mirror particles (vx reversed, flagged MAX_INDEX).
 * ================================================================ */
void mkLinkedList2D_sod(
		SimParameters *simpar,
		postype cellsize,
		postype xmin,
		postype ymin,
		postype xmax,
		postype ymax,
		void (*paddingTreeAllParticle)(SimParameters *, postype)
		){
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;
	int mx = BASICCELL_MX(simpar);
	int my = BASICCELL_MY(simpar);
	CellType *cells = VORO_BASICCELL(simpar);
	postype Lx_lo = SIMBOX(simpar).x.min;
	postype Lx_hi = SIMBOX(simpar).x.max;

	for(i=0;i<mx*my;i++){ cells[i].link = NULL; cells[i].nmem = 0; }

	/* Bin local particles */
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		int ix = ((bpi->x-xmin)/cellsize);
		int iy = ((bpi->y-ymin)/cellsize);
		int index = ix+mx*iy;
		if(index >= mx*my || index < 0) continue;
		struct linkedlisttype *tmp = cells[index].link;
		cells[index].link = (struct linkedlisttype*)bpi;
		cells[index].nmem++;
		bpi->next = tmp;
	}

	/* Periodic padding (X and Y) */
	paddingTreeAllParticle(simpar, cellsize);

	/* Compact out X-wraparound padding (x < Lx_lo or x >= Lx_hi) */
	char *bpp_raw = (char*)VORORK4_TBPP(simpar);
	int mpad = 0;
	for(i=0;i<VORO_NPAD(simpar);i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		if(bppi->x >= Lx_lo && bppi->x < Lx_hi){
			if(mpad != i) memcpy(bpp_raw + mpad*p_size, bpp_raw + i*p_size, p_size);
			mpad++;
		}
	}

	/* Count wall mirrors for both walls (local + kept-padding) */
	int nmirror = 0;
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(bpi->x - Lx_lo < cellsize) nmirror++;
		if(Lx_hi - bpi->x < cellsize) nmirror++;
	}
	for(i=0;i<mpad;i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		if(bppi->x - Lx_lo < cellsize) nmirror++;
		if(Lx_hi - bppi->x < cellsize) nmirror++;
	}

	if(VORO_NPAD(simpar) != (mpad + nmirror)){
		VORORK4_TBPP(simpar) = (treevorork4particletype*)
			realloc(VORORK4_TBPP(simpar), p_size * (mpad + nmirror));
	}
	bpp_raw = (char*)VORORK4_TBPP(simpar);
	char *cursor = bpp_raw + mpad*p_size;

	/* Left-wall mirrors from local */
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(bpi->x - Lx_lo < cellsize){
			memcpy(cursor, bpi, p_size);
			treevorork4particletype *gp = (treevorork4particletype*)cursor;
			gp->u4if.indx = MAX_INDEX;
			gp->x = 2.0*Lx_lo - bpi->x;
			gp->vx = -bpi->vx;
			CLEAR_FLAG(gp);
			SET_FLAG(gp, BoundaryGhostflag);
			SET_FLAG(gp, VOROflag);
			cursor += p_size;
		}
	}
	/* Right-wall mirrors from local */
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(Lx_hi - bpi->x < cellsize){
			memcpy(cursor, bpi, p_size);
			treevorork4particletype *gp = (treevorork4particletype*)cursor;
			gp->u4if.indx = MAX_INDEX;
			gp->x = 2.0*Lx_hi - bpi->x;
			gp->vx = -bpi->vx;
			CLEAR_FLAG(gp);
			SET_FLAG(gp, BoundaryGhostflag);
			SET_FLAG(gp, VOROflag);
			cursor += p_size;
		}
	}
	/* Left-wall mirrors from kept padding (y-periodic images near wall) */
	for(i=0;i<mpad;i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		if(bppi->x - Lx_lo < cellsize){
			memcpy(cursor, bppi, p_size);
			treevorork4particletype *gp = (treevorork4particletype*)cursor;
			gp->u4if.indx = MAX_INDEX;
			gp->x = 2.0*Lx_lo - bppi->x;
			gp->vx = -bppi->vx;
			CLEAR_FLAG(gp);
			SET_FLAG(gp, BoundaryGhostflag);
			SET_FLAG(gp, VOROflag);
			cursor += p_size;
		}
	}
	/* Right-wall mirrors from kept padding */
	for(i=0;i<mpad;i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		if(Lx_hi - bppi->x < cellsize){
			memcpy(cursor, bppi, p_size);
			treevorork4particletype *gp = (treevorork4particletype*)cursor;
			gp->u4if.indx = MAX_INDEX;
			gp->x = 2.0*Lx_hi - bppi->x;
			gp->vx = -bppi->vx;
			CLEAR_FLAG(gp);
			SET_FLAG(gp, BoundaryGhostflag);
			SET_FLAG(gp, VOROflag);
			cursor += p_size;
		}
	}
	VORO_NPAD(simpar) = mpad + nmirror;

	/* Bin all padding (y-periodic + wall mirrors) into cells */
	bpp_raw = (char*)VORORK4_TBPP(simpar);
	for(i=0;i<VORO_NPAD(simpar);i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		int ix = ((bppi->x-xmin)/cellsize);
		int iy = ((bppi->y-ymin)/cellsize);
		int index = ix+mx*iy;
		if(index >= mx*my || index < 0) continue;
		struct linkedlisttype *tmp = cells[index].link;
		cells[index].link = (struct linkedlisttype*)bppi;
		cells[index].nmem++;
		bppi->next = tmp;
	}
}

/* ================================================================
 * mkLinkedList2D_sedov2d:
 *   Reflecting walls on all four sides (x=Lx_lo, Lx_hi, y=Ly_lo, Ly_hi).
 *   Used for the 2D Sedov blast wave. Periodic padding from
 *   paddingTreeAllParticle() is compacted to drop both x- and y-
 *   wraparound images, then 4-wall mirror particles are appended
 *   (vx,vy reversed at the corresponding wall, indx=MAX_INDEX).
 * ================================================================ */
void mkLinkedList2D_sedov2d(
		SimParameters *simpar,
		postype cellsize,
		postype xmin,
		postype ymin,
		postype xmax,
		postype ymax,
		void (*paddingTreeAllParticle)(SimParameters *, postype)
		){
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;
	int mx = BASICCELL_MX(simpar);
	int my = BASICCELL_MY(simpar);
	CellType *cells = VORO_BASICCELL(simpar);
	postype Lx_lo = SIMBOX(simpar).x.min;
	postype Lx_hi = SIMBOX(simpar).x.max;
	postype Ly_lo = SIMBOX(simpar).y.min;
	postype Ly_hi = SIMBOX(simpar).y.max;

	for(i=0;i<mx*my;i++){ cells[i].link = NULL; cells[i].nmem = 0; }

	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		int ix = ((bpi->x-xmin)/cellsize);
		int iy = ((bpi->y-ymin)/cellsize);
		int index = ix+mx*iy;
		if(index >= mx*my || index < 0) continue;
		struct linkedlisttype *tmp = cells[index].link;
		cells[index].link = (struct linkedlisttype*)bpi;
		cells[index].nmem++;
		bpi->next = tmp;
	}

	paddingTreeAllParticle(simpar, cellsize);

	/* Drop wraparound padding in BOTH x and y: keep only padding inside box */
	char *bpp_raw = (char*)VORORK4_TBPP(simpar);
	int mpad = 0;
	for(i=0;i<VORO_NPAD(simpar);i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		if(bppi->x >= Lx_lo && bppi->x < Lx_hi &&
		   bppi->y >= Ly_lo && bppi->y < Ly_hi){
			if(mpad != i) memcpy(bpp_raw + mpad*p_size, bpp_raw + i*p_size, p_size);
			mpad++;
		}
	}

	/* Count wall mirrors over local + kept padding for all 4 walls */
	int nmirror = 0;
	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(bpi->x - Lx_lo < cellsize) nmirror++;
		if(Lx_hi - bpi->x < cellsize) nmirror++;
		if(bpi->y - Ly_lo < cellsize) nmirror++;
		if(Ly_hi - bpi->y < cellsize) nmirror++;
	}
	for(i=0;i<mpad;i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		if(bppi->x - Lx_lo < cellsize) nmirror++;
		if(Lx_hi - bppi->x < cellsize) nmirror++;
		if(bppi->y - Ly_lo < cellsize) nmirror++;
		if(Ly_hi - bppi->y < cellsize) nmirror++;
	}

	if(VORO_NPAD(simpar) != (mpad + nmirror)){
		VORORK4_TBPP(simpar) = (treevorork4particletype*)
			realloc(VORORK4_TBPP(simpar), p_size * (mpad + nmirror));
	}
	bpp_raw = (char*)VORORK4_TBPP(simpar);
	char *cursor = bpp_raw + mpad*p_size;

	#define _SEDOV_MIRROR_X(SRC,XW,SIGN) do { \
		treevorork4particletype *gp = (treevorork4particletype*)cursor; \
		memcpy(cursor, (SRC), p_size); \
		gp->u4if.indx = MAX_INDEX; \
		gp->x = 2.0*(XW) - (SRC)->x; \
		gp->vx = -(SRC)->vx; \
		CLEAR_FLAG(gp); SET_FLAG(gp, BoundaryGhostflag); SET_FLAG(gp, VOROflag); \
		cursor += p_size; \
	} while(0)
	#define _SEDOV_MIRROR_Y(SRC,YW,SIGN) do { \
		treevorork4particletype *gp = (treevorork4particletype*)cursor; \
		memcpy(cursor, (SRC), p_size); \
		gp->u4if.indx = MAX_INDEX; \
		gp->y = 2.0*(YW) - (SRC)->y; \
		gp->vy = -(SRC)->vy; \
		CLEAR_FLAG(gp); SET_FLAG(gp, BoundaryGhostflag); SET_FLAG(gp, VOROflag); \
		cursor += p_size; \
	} while(0)

	for(i=0;i<np;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(bpi->x - Lx_lo < cellsize) _SEDOV_MIRROR_X(bpi, Lx_lo, -1);
		if(Lx_hi - bpi->x < cellsize) _SEDOV_MIRROR_X(bpi, Lx_hi, +1);
		if(bpi->y - Ly_lo < cellsize) _SEDOV_MIRROR_Y(bpi, Ly_lo, -1);
		if(Ly_hi - bpi->y < cellsize) _SEDOV_MIRROR_Y(bpi, Ly_hi, +1);
	}
	for(i=0;i<mpad;i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		if(bppi->x - Lx_lo < cellsize) _SEDOV_MIRROR_X(bppi, Lx_lo, -1);
		if(Lx_hi - bppi->x < cellsize) _SEDOV_MIRROR_X(bppi, Lx_hi, +1);
		if(bppi->y - Ly_lo < cellsize) _SEDOV_MIRROR_Y(bppi, Ly_lo, -1);
		if(Ly_hi - bppi->y < cellsize) _SEDOV_MIRROR_Y(bppi, Ly_hi, +1);
	}
	#undef _SEDOV_MIRROR_X
	#undef _SEDOV_MIRROR_Y
	VORO_NPAD(simpar) = mpad + nmirror;

	bpp_raw = (char*)VORORK4_TBPP(simpar);
	for(i=0;i<VORO_NPAD(simpar);i++){
		treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
		int ix = ((bppi->x-xmin)/cellsize);
		int iy = ((bppi->y-ymin)/cellsize);
		int index = ix+mx*iy;
		if(index >= mx*my || index < 0) continue;
		struct linkedlisttype *tmp = cells[index].link;
		cells[index].link = (struct linkedlisttype*)bppi;
		cells[index].nmem++;
		bppi->next = tmp;
	}
}

#ifdef GFS_MATERIAL_SEARCH_EXTENT
#include "../gfs_power_search_extent.h"
/* Computational capacity, never a change to the physical domain. One width
 * feeds the grid, periodic images, RT reflections, and halo-state refresh.
 * The qualified material driver currently permits one MPI rank only. */
static struct {
 SimParameters *context;
 double domain[4],cell,time,halo;
 int active,valid,kind;
} gfs_material_search_capacity;
static int gfs_material_search_begin(SimParameters*s,int active,double time){
 double domain[4]={Xmin_HydroExam(s),Ymin_HydroExam(s),Xmax_HydroExam(s),Ymax_HydroExam(s)};
 double cell=BASICCELL_CELLWIDTH(s);
 if(!active){memset(&gfs_material_search_capacity,0,sizeof(gfs_material_search_capacity));return 1;}
 if(NID(s)!=1||!(cell>0)||!isfinite(cell)||!isfinite(time))return 0;
 for(int d=0;d<2;d++)if(!isfinite(domain[d])||!isfinite(domain[d+2])||!(domain[d+2]>domain[d]))return 0;
 if(!gfs_material_search_capacity.valid||gfs_material_search_capacity.kind!=active||gfs_material_search_capacity.context!=s||
    gfs_material_search_capacity.cell!=cell||time<gfs_material_search_capacity.time||
    memcmp(domain,gfs_material_search_capacity.domain,sizeof(domain))){
  memset(&gfs_material_search_capacity,0,sizeof(gfs_material_search_capacity));
  gfs_material_search_capacity.context=s;gfs_material_search_capacity.cell=cell;
  memcpy(gfs_material_search_capacity.domain,domain,sizeof(domain));
 }
 gfs_material_search_capacity.active=1;gfs_material_search_capacity.valid=1;
 gfs_material_search_capacity.kind=active;gfs_material_search_capacity.time=time;return 1;
}
#endif
postype gfs_kepler_halo_width(postype cellsize){
 const char *s=getenv("GFS_KEPLER_HALO_CELLS");double cells=1.;
 if(s&&s[0]){
  char *end=NULL;double value=strtod(s,&end);
  if(end!=s&&!*end&&value>=1.&&value<=64.)cells=value;
 }
 postype width=(postype)(cellsize*cells);
#ifdef GFS_MATERIAL_SEARCH_EXTENT
 if(gfs_material_search_capacity.active)
  width=fmax(width,gfs_material_search_capacity.halo);
#endif
 return width;
}
#ifdef GFS_MATERIAL_SEARCH_EXTENT
static int gfs_material_search_extent(SimParameters*s,double*xmin,double*ymin,
 double*xmax,double*ymax,const double*deficit){
 if(gfs_material_cylinder_mode())return gfs_material_cylinder_search_extent(s,xmin,ymin,xmax,ymax,deficit);
 if(!gfs_material_search_capacity.active||gfs_material_search_capacity.context!=s)
  return deficit?-1:0; /* No automatic extension of finite exterior samples. */
 if(NID(s)!=1)return -1;
 double cell=gfs_material_search_capacity.cell,halo=gfs_kepler_halo_width(cell);
 double *domain=gfs_material_search_capacity.domain;
 double lo[2]={domain[0]-halo,domain[1]-halo},hi[2]={domain[2]+halo,domain[3]+halo};
 double zero[4]={0};int changed=0;
 if(gfs_power_expand_search_box(2,cell,zero,lo,hi)<0)return -1;
 if(deficit){
  changed=gfs_power_expand_search_box(2,cell,deficit,lo,hi);if(changed<0)return -1;
  if(changed){
   double old=halo;
   for(int d=0;d<2;d++)halo=fmax(halo,fmax(domain[d]-lo[d],hi[d]-domain[d+2]));
   if(!(halo>old)||!isfinite(halo))return -1;
   /* The existing image callbacks supply one translated/reflected layer.
    * Do not pretend that enlarging empty bins supplies additional layers. */
   for(int d=0;d<2;d++)if(!(halo<domain[d+2]-domain[d]))return -1;
   for(int d=0;d<2;d++){lo[d]=domain[d]-halo;hi[d]=domain[d+2]+halo;}
   if(gfs_power_expand_search_box(2,cell,zero,lo,hi)<0)return -1;
   gfs_material_search_capacity.halo=halo;
   fprintf(stderr,"[MATERIAL_SEARCH_EXTEND] old=%.17g new=%.17g bin=%.17g deficit=%.17g,%.17g,%.17g,%.17g bounds=%.17g,%.17g,%.17g,%.17g\n",
    old,halo,cell,deficit[0],deficit[1],deficit[2],deficit[3],lo[0],lo[1],hi[0],hi[1]);
  }
 }
 *xmin=lo[0];*ymin=lo[1];*xmax=hi[0];*ymax=hi[1];return changed;
}
#endif

void mkLinkedList2D_oExam(
		SimParameters *simpar,
		postype cellsize,
		postype xmin,
		postype ymin,
		postype xmax,
		postype ymax,
		void (*paddingTreeAllParticle)(SimParameters *, postype)
		){
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	int np = VORO_NP(simpar);
    int i,j,k;
    int mx,my;

    mx = BASICCELL_MX(simpar);
    my = BASICCELL_MY(simpar);

	CellType *cells = VORO_BASICCELL(simpar);

	for(i=0;i<mx*my;i++) {
        cells[i].link = NULL;
        cells[i].nmem = 0;
    }
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
        treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
        int ix,iy;
        ix = ((bpi->x-xmin)/cellsize);
        iy = ((bpi->y-ymin)/cellsize);
        postype xhi = xmin + mx*cellsize;
        postype yhi = ymin + my*cellsize;
        postype edge_tol = (postype)1.0e-6 * cellsize;
        if(ix == mx && fabs((double)(bpi->x-xhi)) <= edge_tol) ix = mx-1;
        if(iy == my && fabs((double)(bpi->y-yhi)) <= edge_tol) iy = my-1;
        if(ix < 0 || ix >= mx || iy < 0 || iy >= my){
            fprintf(stderr,
                "[LINKED_LIST_OOB] rank=%d kind=local id=%ld xy=(%.12g,%.12g) grid=[%.12g,%.12g)x[%.12g,%.12g) dims=%d,%d cell=%.12g\n",
                MYID(simpar), (long)PINDX(bpi), (double)bpi->x, (double)bpi->y,
                (double)xmin, (double)xhi, (double)ymin, (double)yhi,
                mx, my, (double)cellsize);
            fflush(stderr);
            MPI_Abort(MPI_COMM(simpar), 97);
            return;
        }
        int index = ix+mx*iy;
        struct linkedlisttype *tmp = cells[index].link;
        cells[index].link = (struct linkedlisttype*)bpi;
        cells[index].nmem ++;
        bpi->next = tmp;
    }
	// now for the particle padding from other ranks
	paddingTreeAllParticle(simpar, cellsize);
    char *bpp_raw = (char*)VORORK4_TBPP(simpar);
    for(i=0;i<VORO_NPAD(simpar);i++){
        treevorork4particletype *bppi = (treevorork4particletype*)(bpp_raw + i*p_size);
        int ix,iy;
        ix = ((bppi->x-xmin)/cellsize);
        iy = ((bppi->y-ymin)/cellsize);
        postype xhi = xmin + mx*cellsize;
        postype yhi = ymin + my*cellsize;
        postype edge_tol = (postype)1.0e-6 * cellsize;
        if(ix == mx && fabs((double)(bppi->x-xhi)) <= edge_tol) ix = mx-1;
        if(iy == my && fabs((double)(bppi->y-yhi)) <= edge_tol) iy = my-1;
        if(ix < 0 || ix >= mx || iy < 0 || iy >= my){
            fprintf(stderr,
                "[LINKED_LIST_OOB] rank=%d kind=padding id=%ld xy=(%.12g,%.12g) grid=[%.12g,%.12g)x[%.12g,%.12g) dims=%d,%d cell=%.12g\n",
                MYID(simpar), (long)PINDX(bppi), (double)bppi->x, (double)bppi->y,
                (double)xmin, (double)xhi, (double)ymin, (double)yhi,
                mx, my, (double)cellsize);
            fflush(stderr);
            MPI_Abort(MPI_COMM(simpar), 98);
            return;
        }
        int index = ix+mx*iy;
        struct linkedlisttype *tmp = cells[index].link;
        cells[index].link = (struct linkedlisttype*)bppi;
        cells[index].nmem ++;
        bppi->next = tmp;
    }
}



#include "gfs_material_noh_padding.inc"

void updateDenW2Pressure2D(
		SimParameters *simpar, 
		postype xmin, postype ymin, postype xmax, postype ymax,
		 postype Gamma,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype)),
		postype Dtime
		){
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	int isave = -1;


	det2d_dpqRK4(simpar, paddingAllTreeParticles);
	int i;
	/*
	for(i=0;i<nbp;i++){
		bp[i].w2 = MIN(bp[i].w2, bp[i].w2ceil);
	}
	*/
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)bp;
	for(i=0;i<nbp;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(GAS_Kappa(simpar) <0) { 
			bpi->w2 = -GAS_Kappa(simpar); 
		} 
		else if (GAS_Kappa(simpar) >0){ 
			bpi->w2hydro = getw2forHydroParticle(simpar, bpi, Dtime);
			applyW2Controls(simpar, bpi, Dtime);
		}
	}
	/*
	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;
	*/
	postype cellsize;
	cellsize = BASICCELL_CELLWIDTH(simpar);
    int mx, my;
    BASICCELL_MX(simpar) = mx = ceil((xmax-xmin)/cellsize);
    BASICCELL_MY(simpar) = my = ceil((ymax-ymin)/cellsize);
//	DEBUGPRINT("P%d has mxy = %d %d cellsize= %g\n", MYID(simpar), mx,my,cellsize);


	CellType *cells = (VORO_BASICCELL(simpar) = (CellType*)my_malloc(sizeof(CellType)*mx*my));
	mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingAllTreeParticles);

    int iy;
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for(iy=0;iy<my;iy++){
    	int mp=1000;
    	Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
    	postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
		int ix;
        for(ix=0;ix<mx;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighboringBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
			int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i); 
                center.csound = p[i].csound;
                center.w2 = p[i].w2;


                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
				treevorork4particletype *ibp = p[i].bp;
//                ibp->volume = Area2DPolygon(vorocorner, mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);
                ibp->den = ibp->mass/ibp->volume;
				/*
                ibp->csound = sqrt(Gamma*ibp->pressure/ibp->den);
                ibp->pressure = ibp->ie/ibp->volume*(Gamma-1);
				*/
            }
            if(np>0) free(p);
			if(nneigh>0) {
				free(neighbors); free(neighwork);
			}

        }
        free(vorocorner);
    }
	for(i=0;i<nbp;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		bpi->pressure = bpi->ie/bpi->volume*(Gamma-1);
		bpi->csound = sqrt(Gamma*bpi->pressure/bpi->den);
	}
	// finalize mkLinkedList2D by my_free memory spaces (cell & boundary ghost particles)
	my_free(VORO_BASICCELL(simpar));
	my_free(VORORK4_TBPP(simpar));
}

/* ================================================================
 *  updateDenW2Pressure2D_kNN:
 *  k-NN based density/pressure computation. No cell grid needed.
 *  Uses pre-built tree from buildTree2D.
 * ================================================================ */
void updateDenW2Pressure2D_kNN(SimParameters *simpar,
		postype xmin, postype ymin, postype xmax, postype ymax, postype Gamma,
		TStruct *tree, TPtlStruct *ptl, int nptl, postype Dtime,
		int (*skipBP)(treevorork4particletype *)){
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	int nbp = VORO_NP(simpar);
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	int i;

	/* Debug: check ie at function entry (disabled for performance) */

	/* Update w2 from kappa setting */
	for(i=0;i<nbp;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		if(GAS_Kappa(simpar) <0){
			bpi->w2 = -GAS_Kappa(simpar);
		}
		else if(GAS_Kappa(simpar) >0){
			bpi->w2hydro = getw2forHydroParticle(simpar, bpi, Dtime);
			applyW2Controls(simpar, bpi, Dtime);
		}
	}

	/* Debug: ie after w2 loop (disabled for performance) */

	int K_START = 32;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<nbp;i++){
		int skip_this = 0;
		if(skipBP){
			treevorork4particletype *bpi_chk = (treevorork4particletype*)(bp_raw + i*p_size);
			if(skipBP(bpi_chk)) skip_this = 1;
		}
		if(!skip_this){

		int mp = 1000;
		Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		Voro2D_point neighbors[MAX_NUM_NEAR];
		Voro2D_point neighwork[MAX_NUM_NEAR];
		memset(neighwork, 0, sizeof(neighwork));
		PosType maxr;
		int K = K_START;
		int nfound, ip;

		/* Adaptive kNN with retry (no goto/continue — Intel OpenMP safe) */
		int knn_ok = 0;
		while(!knn_ok){
			nfound = searchKNN2D(ptl+i, K, tree, neighbors, &maxr);
			if(nfound < 3 || maxr < 1e-20) break;

			Voro2D_point center;
			treevorork4particletype *ibp_tmp = (treevorork4particletype*)(ptl[i].bp);
			center.x = ibp_tmp->x;
			center.y = ibp_tmp->y;
			center.indx = PINDX(ibp_tmp);
			center.csound = ibp_tmp->csound;
			center.w2 = ibp_tmp->w2;

			ip = Voro2D_FindVC(&center, neighbors, neighwork, nfound, vorocorner, mp, boxsize);

			/* Completeness check */
			Voro2D_Corner *vtmp = vorocorner;
			postype maxvert2 = 0;
			do {
				postype dx = vtmp->x - center.x;
				postype dy = vtmp->y - center.y;
				postype d2 = dx*dx + dy*dy;
				if(d2 > maxvert2) maxvert2 = d2;
				vtmp = vtmp->upperlink;
			} while(vtmp != vorocorner);
			if(sqrt(maxvert2) > 0.95*maxr && K < MAX_NUM_NEAR){
				K = MIN(K*2, MAX_NUM_NEAR);
			} else {
				knn_ok = 1;
			}
		}

		if(knn_ok){
		treevorork4particletype *ibp = (treevorork4particletype*)(ptl[i].bp);

		get2dAreaAvgNeighorPressure(ibp, vorocorner, neighwork, bp);
		ibp->den = ibp->mass / ibp->volume;

		/* Debug: check particles with large volume */
		if(ibp->volume > 0.01){
			/* Count corners and big-box faces */
			int ncorners = 0, nbigbox = 0;
			Voro2D_Corner *dtmp = vorocorner;
			do {
				ncorners++;
				if(dtmp->upperrelated < 0) nbigbox++;
				dtmp = dtmp->upperlink;
			} while(dtmp != vorocorner);
/*			DEBUGPRINT("P%d kNN big cell: PINDX=%ld pos=(%g,%g) vol=%g nfound=%d K=%d maxr=%g ncorners=%d nbigbox=%d ip=%d\n",
				MYID(simpar), PINDX(ibp), ibp->x, ibp->y, ibp->volume,
				nfound, K, maxr, ncorners, nbigbox, ip); */
		}
		} /* if(knn_ok) */

		free(vorocorner);
		} /* if(!skip_this) */
	}

	/* Debug: check ie after kNN Voronoi loop */
	{
		int bad = 0;
		for(i=0;i<nbp;i++){
			treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
			if(bpi->ie < 0){
				if(bad < 3)
					DEBUGPRINT("P%d kNN POST-VORO bad ie: i=%d PINDX=%ld ie=%g vol=%g pos=(%g,%g)\n",
						MYID(simpar), i, PINDX(bpi), bpi->ie, bpi->volume, bpi->x, bpi->y);
				bad++;
			}
		}
		if(bad > 0) DEBUGPRINT("P%d kNN POST-VORO: %d particles with negative ie\n", MYID(simpar), bad);
	}

	/* Global pressure/csound update (stride-aware for av_mode >= 1) */
	{
		int neg_ie = 0, neg_vol = 0, has_wall = 0;
		for(i=0;i<nbp;i++){
			treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
			if(bpi->ie < 0 && neg_ie < 3){
				DEBUGPRINT("P%d kNN pre-update: i=%d PINDX=%ld ie=%g vol=%g mass=%g pos=(%g,%g)\n",
						MYID(simpar), i, PINDX(bpi), bpi->ie, bpi->volume, bpi->mass,
						bpi->x, bpi->y);
				neg_ie++;
			}
			if(bpi->volume <= 0 && neg_vol < 3){
				DEBUGPRINT("P%d kNN bad vol: i=%d PINDX=%ld vol=%g\n",
						MYID(simpar), i, PINDX(bpi), bpi->volume);
				neg_vol++;
			}
		}
	}
	for(i=0;i<nbp;i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		bpi->pressure = bpi->ie/bpi->volume*(Gamma-1);
		if(bpi->pressure <= 0){
			static int pfloor_warn = 0;
			if(pfloor_warn < 10)
				DEBUGPRINT("P%d P-floor: i=%d PINDX=%ld ie=%g vol=%g P=%g pos=(%g,%g)\n",
					MYID(simpar), i, PINDX(bpi), bpi->ie, bpi->volume, bpi->pressure,
					bpi->x, bpi->y);
			pfloor_warn++;
			postype p_old = bpi->csound * bpi->csound * bpi->den / Gamma;
			postype p_floor = (p_old > 0) ? 0.01 * p_old : 1e-6;
			if(p_floor < 1e-6) p_floor = 1e-6;
			bpi->pressure = p_floor;
			bpi->ie = p_floor * bpi->volume / (Gamma-1);
		}
		bpi->csound = sqrt(Gamma*bpi->pressure/bpi->den);
		if(isnan(bpi->csound)){
			DEBUGPRINT("P%d kNN_den NaN at i=%d PINDX=%ld: ie=%g vol=%g den=%g P=%g mass=%g pos=(%g,%g)\n",
					MYID(simpar), i, PINDX(bpi), bpi->ie, bpi->volume, bpi->den, bpi->pressure,
					bpi->mass, bpi->x, bpi->y);
		}
	}
}

/* ================================================================
 *  Voro2D_SutherlandHodgman_CPU:
 *  Sutherland-Hodgman polygon clipping tessellation (array-based).
 *  Same algorithm as the GPU kernel, ported to plain C for benchmarking.
 *  Input: center (x,y,w2), neighbors (relative coords, sorted by drad2).
 *  Output: volume.  out_nfaces = number of polygon faces.
 * ================================================================ */
#ifdef TESS_BENCHMARK
#define SH_MAX_CORNERS 64
static double Voro2D_SutherlandHodgman_CPU(
	double w2c,
	Voro2D_point *neighbors, int nneigh,
	double boxsize, int *out_nfaces)
{
	double halfbox = 0.5 * boxsize;
	double poly_x[SH_MAX_CORNERS], poly_y[SH_MAX_CORNERS];
	double tmp_x[SH_MAX_CORNERS], tmp_y[SH_MAX_CORNERS];
	int nc = 4;
	poly_x[0] = -halfbox; poly_y[0] = -halfbox;
	poly_x[1] =  halfbox; poly_y[1] = -halfbox;
	poly_x[2] =  halfbox; poly_y[2] =  halfbox;
	poly_x[3] = -halfbox; poly_y[3] =  halfbox;

	double maxdist2 = halfbox * sqrt(3.0);

	for (int ni = 0; ni < nneigh; ni++) {
		if (neighbors[ni].drad2 > maxdist2) break;

		double nx_n = neighbors[ni].x, ny_n = neighbors[ni].y;
		double dist2 = nx_n*nx_n + ny_n*ny_n;
		double wfrac = 0.5 + 0.5*(w2c - neighbors[ni].w2)/dist2;
		if(wfrac < 0.05) wfrac = 0.05; else if(wfrac > 0.95) wfrac = 0.95;
		double threshold = wfrac * dist2;

		int out_count = 0;
		for (int e = 0; e < nc && out_count < SH_MAX_CORNERS-2; e++) {
			int e_next = (e+1) % nc;
			double ax = poly_x[e],    ay = poly_y[e];
			double bx = poly_x[e_next], by = poly_y[e_next];
			double da = ax*nx_n + ay*ny_n;
			double db = bx*nx_n + by*ny_n;
			int a_in = (da <= threshold);
			int b_in = (db <= threshold);

			if (a_in && b_in) {
				tmp_x[out_count] = ax;
				tmp_y[out_count] = ay;
				out_count++;
			} else if (a_in && !b_in) {
				tmp_x[out_count] = ax;
				tmp_y[out_count] = ay;
				out_count++;
				double denom = db - da;
				double t = (fabs(denom) > 1e-30) ? (threshold - da)/denom : wfrac;
				if (t < 1e-9) t = 1e-9;
				if (t > 1.0 - 1e-9) t = 1.0 - 1e-9;
				tmp_x[out_count] = ax + t*(bx-ax);
				tmp_y[out_count] = ay + t*(by-ay);
				out_count++;
			} else if (!a_in && b_in) {
				double denom = db - da;
				double t = (fabs(denom) > 1e-30) ? (threshold - da)/denom : wfrac;
				if (t < 1e-9) t = 1e-9;
				if (t > 1.0 - 1e-9) t = 1.0 - 1e-9;
				tmp_x[out_count] = ax + t*(bx-ax);
				tmp_y[out_count] = ay + t*(by-ay);
				out_count++;
			}
		}
		nc = out_count;
		for (int e = 0; e < nc; e++) {
			poly_x[e] = tmp_x[e]; poly_y[e] = tmp_y[e];
		}
		if (nc < 3) break;

		double new_max = 0;
		for (int e = 0; e < nc; e++) {
			double cd = poly_x[e]*poly_x[e] + poly_y[e]*poly_y[e];
			if (cd > new_max) new_max = cd;
		}
		maxdist2 = new_max;
	}

	/* Vertex merging (same as GPU kernel) */
	{
		double max_edge2 = 0;
		for (int e = 0; e < nc; e++) {
			int en = (e+1) % nc;
			double dx = poly_x[en]-poly_x[e], dy = poly_y[en]-poly_y[e];
			double e2 = dx*dx + dy*dy;
			if (e2 > max_edge2) max_edge2 = e2;
		}
		double merge_eps2 = max_edge2 * 1e-6;
		if (merge_eps2 < 1e-30) merge_eps2 = 1e-30;
		int new_nc = 0;
		for (int e = 0; e < nc; e++) {
			int en = (e+1) % nc;
			double dx = poly_x[en]-poly_x[e], dy = poly_y[en]-poly_y[e];
			if (dx*dx + dy*dy > merge_eps2) {
				tmp_x[new_nc] = poly_x[e];
				tmp_y[new_nc] = poly_y[e];
				new_nc++;
			}
		}
		if (new_nc >= 3 && new_nc < nc) {
			nc = new_nc;
			for (int e = 0; e < nc; e++) {
				poly_x[e] = tmp_x[e]; poly_y[e] = tmp_y[e];
			}
		}
	}

	/* Shoelace volume */
	double area = 0;
	for (int e = 0; e < nc; e++) {
		int en = (e+1) % nc;
		area += poly_x[e]*poly_y[en] - poly_y[e]*poly_x[en];
	}
	*out_nfaces = nc;
	return 0.5 * fabs(area);
}
#undef SH_MAX_CORNERS
#endif /* TESS_BENCHMARK */

/* ================================================================
 *  updateDenW2Pressure2DBlend:
 *  Same as updateDenW2Pressure2D but for treevorostressrk4particletype.
 *  Also computes velocity gradient (∇⊗v) via Gauss divergence theorem
 *  and NS stress tensor τ per cell when av_mode >= 1.
 * ================================================================ */
/* Volume-constrained Laguerre weights, no Riemann solve.
 * Target areas follow dV/dt = -V div v from the previous geometric
 * velocity gradient. Weights are a damped diagonal Newton step so the
 * Laguerre cells realize those areas. A constant added to every w2 is
 * removed; it does not move the radical planes. */
static int sedov_lagvol_on(void){
	static int cached = -1;
	if(cached < 0){
		const char *e = getenv("SEDOV_LAGVOL");
		cached = (e && e[0]=='1') ? 1 : 0;
	}
	return cached;
}

static double *lag_vt, *lag_sw;
static size_t lag_vt_cap;
static int lag_vt_ready, lag_sw_ready;

static double *lag_vt_at(size_t indx){
	if(indx >= lag_vt_cap){
		size_t ncap = lag_vt_cap ? lag_vt_cap : 1024;
		while(ncap <= indx) ncap *= 2;
		double *grown = (double*)realloc(lag_vt, ncap*sizeof(double));
		double *sgrown = (double*)realloc(lag_sw, ncap*sizeof(double));
		if(!grown || !sgrown) return NULL;
		memset(grown + lag_vt_cap, 0, (ncap - lag_vt_cap)*sizeof(double));
		memset(sgrown + lag_vt_cap, 0, (ncap - lag_vt_cap)*sizeof(double));
		lag_vt = grown;
		lag_sw = sgrown;
		lag_vt_cap = ncap;
	}
	return lag_vt + indx;
}

static void laguerre_volume_newton(
		SimParameters *simpar,
		postype xmin, postype ymin, postype xmax, postype ymax,
		postype boxsize, postype cellsize, int mx, int my,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int, int, int *),
		void mkLinkedList2D(SimParameters *, postype, postype, postype, postype, postype,
			void (*)(SimParameters *, postype)),
		postype Dtime, int advance)
{
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype dx = SIMBOX(simpar).x.max / NX(simpar);
	(void)dx;
	/* One corrector: ω_pred = ω^n, then a single Laplacian step. */
	int iter, niter = 1;
	size_t max_indx = 0;
	for(int i=0;i<nbp;i++){
		size_t id = (size_t)PINDX(bp+i);
		if(id > max_indx) max_indx = id;
	}
	if(!lag_vt_at(max_indx)) return;

	if(lag_vt_ready && advance && lag_sw_ready){
		double before = 0, after = 0;
		for(int i=0;i<nbp;i++){
			size_t id = (size_t)PINDX(bp+i);
			double *vt = lag_vt_at(id);
			if(!vt || *vt <= 0) continue;
			before += *vt;
			double dV = lag_sw[id] * (double)Dtime;
			if(!isfinite(dV)) dV = 0;
			*vt += dV;
			if(*vt < 1e-8) *vt = 1e-8;
			after += *vt;
		}
		if(after > 0 && before > 0){
			double scale = before / after;
			for(int i=0;i<nbp;i++){
				double *vt = lag_vt_at((size_t)PINDX(bp+i));
				if(vt && *vt > 0) *vt *= scale;
			}
		}
		lag_sw_ready = 0;
	}

	int *loc_of = (int*)malloc(lag_vt_cap * sizeof(int));
	for(size_t k=0;k<lag_vt_cap;k++) loc_of[k] = -1;
	for(int i=0;i<nbp;i++) loc_of[(size_t)PINDX(bp+i)] = i;
	typedef struct { int i, j; double h; } LagEdge;
	LagEdge *edges = (LagEdge*)malloc((size_t)nbp * 24 * sizeof(LagEdge));
	double *rhs = (double*)calloc((size_t)nbp, sizeof(double));
	double *dw = (double*)calloc((size_t)nbp, sizeof(double));
	double *cg_r = (double*)calloc((size_t)nbp, sizeof(double));
	double *cg_p = (double*)calloc((size_t)nbp, sizeof(double));
	double *cg_ap = (double*)calloc((size_t)nbp, sizeof(double));
	double *dmin2 = (double*)malloc((size_t)nbp * sizeof(double));

	for(iter=0; iter<niter; iter++){
		CellType *cells = (VORO_BASICCELL(simpar) = (CellType*)my_malloc(sizeof(CellType)*mx*my));
		mkLinkedList2D(simpar, cellsize, xmin, ymin, xmax, ymax, paddingAllTreeParticles);
		double err = 0, sum_v = 0, sum_t = 0;
		int nedge = 0, nbad = 0;
		double max_ratio = 0;
		memset(rhs, 0, (size_t)nbp*sizeof(double));
		memset(dmin2, 0, (size_t)nbp*sizeof(double));
		for(int iy=0; iy<my; iy++){
			int mp = 1000;
			Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
			for(int ix=0; ix<mx; ix++){
				int np;
				treevorork4particletype *p = find2DCellBP(simpar, ix, iy, &np);
				int nneigh;
				Voro2D_point *neighbors = find2DNeighborBP(simpar, ix, iy, &nneigh);
				Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
				for(int i=0;i<np;i++){
					Voro2D_point center;
					center.x = p[i].x; center.y = p[i].y;
					center.indx = PINDX(p+i);
					center.csound = p[i].csound;
					center.w2 = p[i].w2;
					Voro2D_FindVC(&center, neighbors, neighwork, nneigh, vorocorner, mp, boxsize);
					treevorostressrk4particletype *ibp =
						(treevorostressrk4particletype*)p[i].bp;
					postype area = Area2DPolygon(vorocorner, mp);
					if(!(area > 0) || !isfinite(area)){
						nbad++;
						ibp->w2 = 0;
						ibp->rk4.w2backup = 0;
						continue;
					}
					int li = loc_of[(size_t)PINDX(ibp)];
					postype dmin = 1e30;
					Voro2D_Corner *tmp = vorocorner;
					do {
						if(tmp->upperrelated >= 0 && li >= 0){
							postype dxe = tmp->x - tmp->upperlink->x;
							postype dye = tmp->y - tmp->upperlink->y;
							postype ds = sqrt(dxe*dxe + dye*dye);
							treevorork4particletype *jbp = neighwork[tmp->upperrelated].bp;
							size_t jid = (size_t)PINDX(jbp);
							postype ddx = jbp->x - ibp->x;
							postype ddy = jbp->y - ibp->y;
							postype dist = sqrt(ddx*ddx + ddy*ddy);
							if(dist > 1e-12){
								if(dist < dmin) dmin = dist;
								double h = (double)ds / (2.0*(double)dist);
								int lj = (jid < lag_vt_cap) ? loc_of[jid] : -1;
								if(lj < 0){
									if(nedge < nbp*24)
										edges[nedge++] = (LagEdge){li, -1, h};
								} else if(lj > li){
									if(nedge < nbp*24)
										edges[nedge++] = (LagEdge){li, lj, h};
								}
							}
						}
						tmp = tmp->upperlink;
					} while(tmp != vorocorner);
					if(li >= 0) dmin2[li] = (dmin < 1e29) ? (double)(dmin*dmin) : 0;
					double *vt = lag_vt + (size_t)PINDX(ibp);
					if(!lag_vt_ready){
						if(vt) *vt = (double)area;
					} else if(li >= 0 && vt){
						rhs[li] = *vt - (double)area;
						err += fabs(rhs[li]);
						sum_t += *vt;
					}
					ibp->volume = area;
					sum_v += (double)area;
				}
				free(neighwork); free(neighbors); free(p);
			}
			free(vorocorner);
		}
		my_free(VORO_BASICCELL(simpar));
		VORO_BASICCELL(simpar) = NULL;
		my_free(VORORK4_TBPP(simpar));
		VORORK4_TBPP(simpar) = NULL;
		VORO_NPAD(simpar) = 0;
		if(nbad > 0){
			for(int i=0;i<nbp;i++){
				bp[i].w2 = 0;
				bp[i].rk4.w2backup = 0;
			}
			if(MYID(simpar)==0){
				fprintf(stderr, "[LAGVOL] reject nbad=%d, back to Voronoi\n", nbad);
				fflush(stderr);
			}
			break;
		}
		if(!lag_vt_ready){
			lag_vt_ready = 1;
			if(MYID(simpar)==0){
				fprintf(stderr, "[LAGVOL] init sumV=%g\n", sum_v);
				fflush(stderr);
			}
			break;
		}
		/* H δw = V_target - V. H is the face Laplacian, kernel = constants. */
		double mean = 0;
		for(int i=0;i<nbp;i++) mean += rhs[i];
		mean /= (nbp > 0 ? nbp : 1);
		for(int i=0;i<nbp;i++){ rhs[i] -= mean; dw[i] = 0; cg_r[i] = rhs[i]; cg_p[i] = rhs[i]; }
		double rr = 0;
		for(int i=0;i<nbp;i++) rr += cg_r[i]*cg_r[i];
		double rr0 = rr;
		for(int k=0; k<40 && rr > 1e-18 && rr > 1e-10*rr0; k++){
			for(int i=0;i<nbp;i++) cg_ap[i] = 0;
			for(int e=0;e<nedge;e++){
				int a = edges[e].i, b = edges[e].j;
				double h = edges[e].h;
				cg_ap[a] += h * cg_p[a];
				if(b >= 0){
					cg_ap[b] += h * cg_p[b];
					cg_ap[a] -= h * cg_p[b];
					cg_ap[b] -= h * cg_p[a];
				}
			}
			double denom = 0;
			for(int i=0;i<nbp;i++) denom += cg_p[i]*cg_ap[i];
			if(!(fabs(denom) > 1e-30)) break;
			double alpha = rr / denom;
			for(int i=0;i<nbp;i++){
				dw[i] += alpha * cg_p[i];
				cg_r[i] -= alpha * cg_ap[i];
			}
			double rr2 = 0;
			for(int i=0;i<nbp;i++) rr2 += cg_r[i]*cg_r[i];
			double beta = rr2 / rr;
			for(int i=0;i<nbp;i++) cg_p[i] = cg_r[i] + beta * cg_p[i];
			rr = rr2;
		}
		mean = 0;
		for(int i=0;i<nbp;i++) mean += dw[i];
		mean /= (nbp > 0 ? nbp : 1);
		int ncap = 0;
		for(int i=0;i<nbp;i++){
			double wnew = (double)bp[i].w2 + (dw[i] - mean);
			double cap = dmin2[i] > 0 ? dmin2[i] : 0;
			if(wnew > cap){ wnew = cap; ncap++; }
			if(wnew < 0) wnew = 0;
			if(!isfinite(wnew)) wnew = 0;
			bp[i].w2 = (postype)wnew;
			bp[i].rk4.w2backup = bp[i].w2;
			if(cap > 0){
				double ratio = wnew / cap;
				if(ratio > max_ratio) max_ratio = ratio;
			}
		}
		if(MYID(simpar)==0){
			fprintf(stderr, "[LAGVOL] iter=%d L1=%g sumV=%g sumT=%g ncap=%d max|w2|/dmin2=%g\n",
				iter, err, sum_v, sum_t, ncap, max_ratio);
			fflush(stderr);
		}
	}
	free(loc_of); free(edges); free(rhs); free(dw); free(cg_r); free(cg_p); free(cg_ap); free(dmin2);
}

static int sedov_wsmooth_on(double *kappa)
{
	const char *e = getenv("SEDOV_WSMOOTH");
	if(!e || !e[0]) return 0;
	*kappa = atof(e);
	if(*kappa <= 0) *kappa = 1.0;
	return 1;
}

/* Voronoi volumes are already on the particles. Shift a face only when the
 * two cells are opposite volume extrema (checkerboard). A one-sided jump,
 * such as a shock, is left at the midpoint. Weights are the least-squares
 * Laguerre diagram of those face shifts. */
static void sedov_wsmooth_apply(
		SimParameters *simpar,
		postype xmin, postype ymin, postype xmax, postype ymax,
		postype boxsize, postype cellsize, int mx, int my,
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		postype Gamma)
{
	double kappa;
	if(!sedov_wsmooth_on(&kappa)) return;
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	const int M = 24;
	int *nn = (int*)calloc((size_t)nbp, sizeof(int));
	int *nei = (int*)malloc((size_t)nbp * M * sizeof(int));
	double *flen = (double*)malloc((size_t)nbp * M * sizeof(double));
	double *dd = (double*)malloc((size_t)nbp * M * sizeof(double));
	double *d2 = (double*)malloc((size_t)nbp * M * sizeof(double));
	double *bb = (double*)calloc((size_t)nbp * M, sizeof(double));
	signed char *flag = (signed char*)calloc((size_t)nbp, 1);
	double *w = (double*)calloc((size_t)nbp, sizeof(double));
	double *V = (double*)malloc((size_t)nbp * sizeof(double));
	if(!nn || !nei || !flen || !dd || !d2 || !bb || !flag || !w || !V){
		free(nn); free(nei); free(flen); free(dd); free(d2); free(bb); free(flag); free(w); free(V);
		return;
	}
	for(int i=0;i<nbp;i++) V[i] = bp[i].volume;

	for(int iy=0; iy<my; iy++){
		int mp = 4000;
		Voro2D_Corner *vc = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		for(int ix=0; ix<mx; ix++){
			int np, nneigh;
			treevorork4particletype *p = find2DCellBP(simpar, ix, iy, &np);
			Voro2D_point *neighbors = find2DNeighboringBP(simpar, ix, iy, &nneigh);
			Voro2D_point *nw = (nneigh>0) ? (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh) : NULL;
			for(int i=0;i<np;i++){
				int ii = (int)((treevorostressrk4particletype*)p[i].bp - bp);
				if(ii < 0 || ii >= nbp) continue;
				Voro2D_point center;
				center.x = p[i].x; center.y = p[i].y;
				center.indx = PINDX(p+i);
				center.csound = p[i].csound;
				center.w2 = 0;
				int ip = Voro2D_FindVC(&center, neighbors, nw, nneigh, vc, mp, boxsize);
				if(ip <= 0) continue;
				Voro2D_Corner *c = vc;
				int guard = 0;
				do {
					int ur = c->upperrelated;
					if(ur >= 0 && ur < nneigh && nn[ii] < M){
						treevorostressrk4particletype *jp = (treevorostressrk4particletype*)nw[ur].bp;
						int jj = (int)(jp - bp);
						if(jj >= 0 && jj < nbp && jj != ii){
							int seen = 0;
							for(int t=0;t<nn[ii];t++) if(nei[ii*M+t]==jj) seen = 1;
							if(seen) { c = c->upperlink; if(++guard > mp) break; continue; }
							Voro2D_Corner *c2 = c->upperlink;
							double L = hypot(c2->x - c->x, c2->y - c->y);
							double dx = jp->x - bp[ii].x, dy = jp->y - bp[ii].y;
							double dist = hypot(dx, dy);
							int slot = ii*M + nn[ii];
							nei[slot] = jj;
							flen[slot] = L;
							dd[slot] = dist;
							d2[slot] = dist*dist;
							nn[ii]++;
						}
					}
					c = c->upperlink;
					if(++guard > mp) break;
				} while(c && c != vc);
			}
			if(np>0) free(p);
			if(nneigh>0){ free(neighbors); if(nw) free(nw); }
		}
		free(vc);
	}

	for(int i=0;i<nbp;i++){
		if(nn[i] <= 0) continue;
		int is_max = 1, is_min = 1;
		for(int k=0;k<nn[i];k++){
			double Vn = V[nei[i*M+k]];
			if(!(V[i] > Vn)) is_max = 0;
			if(!(V[i] < Vn)) is_min = 0;
		}
		if(is_max) flag[i] = 1;
		else if(is_min) flag[i] = -1;
	}

	char *tagged = (char*)calloc((size_t)nbp * M, 1);
	int *tdeg = (int*)calloc((size_t)nbp, sizeof(int));
	int ncheck = 0;
	double rsum = 0;
	if(!tagged || !tdeg){
		free(tagged); free(tdeg);
		free(nn); free(nei); free(flen); free(dd); free(d2); free(bb);
		free(flag); free(w); free(V);
		return;
	}
	for(int i=0;i<nbp;i++){
		for(int k=0;k<nn[i];k++){
			int j = nei[i*M+k];
			if(j <= i) continue;
			double dist = dd[i*M+k];
			double L = flen[i*M+k];
			if(L < 1e-15 || dist < 1e-15) continue;
			double nx = (bp[j].x - bp[i].x) / dist;
			double ny = (bp[j].y - bp[i].y) / dist;
			double wm = 0, numm = 0, wp = 0, nump = 0;
			for(int k2=0;k2<nn[i];k2++){
				int kk = nei[i*M+k2];
				if(kk == j) continue;
				double dk = dd[i*M+k2];
				if(dk < 1e-15) continue;
				double xh = (bp[kk].x - bp[i].x) / dk;
				double yh = (bp[kk].y - bp[i].y) / dk;
				double wt = -(nx*xh + ny*yh);
				if(wt < 0) wt = 0;
				wm += wt;
				numm += wt * (V[i] - V[kk]);
			}
			for(int k2=0;k2<nn[j];k2++){
				int mm = nei[j*M+k2];
				if(mm == i) continue;
				double dk = dd[j*M+k2];
				if(dk < 1e-15) continue;
				double xh = (bp[mm].x - bp[j].x) / dk;
				double yh = (bp[mm].y - bp[j].y) / dk;
				double wt = nx*xh + ny*yh;
				if(wt < 0) wt = 0;
				wp += wt;
				nump += wt * (V[mm] - V[j]);
			}
			if(wm < 0.2 || wp < 0.2) continue;
			double gm = numm / wm, gpv = nump / wp;
			double dV = V[j] - V[i];
			if(!(dV*gm < 0 && dV*gpv < 0)) continue;
			/* A shock has a large pressure ratio. A contact is nearly isobaric.
			 * Only the isobaric oscillation may move the face. */
			{
				double pi = bp[i].pressure, pj = bp[j].pressure;
				double pmin = pi < pj ? pi : pj;
				double pmax = pi > pj ? pi : pj;
				if(!(pmin > 0) || pmax > 2.0 * pmin) continue;
			}
			double mag = fabs(dV);
			if(mag > fabs(gm)) mag = fabs(gm);
			if(mag > fabs(gpv)) mag = fabs(gpv);
			double vsmall = V[i] < V[j] ? V[i] : V[j];
			if(mag > 0.25 * vsmall) mag = 0.25 * vsmall;
			double shift = 0.5 * kappa * (dV > 0 ? mag : -mag) / L;
			double smax = 0.45 * 0.5 * dist;
			if(shift > smax) shift = smax;
			if(shift < -smax) shift = -smax;
			double bij = 2.0 * dist * shift;
			bb[i*M+k] = bij;
			tagged[i*M+k] = 1;
			tdeg[i]++; tdeg[j]++;
			for(int k2=0;k2<nn[j];k2++){
				if(nei[j*M+k2] == i){
					bb[j*M+k2] = -bij;
					tagged[j*M+k2] = 1;
					break;
				}
			}
			ncheck++;
			rsum += hypot(0.5*(bp[i].x+bp[j].x) - 0.5, 0.5*(bp[i].y+bp[j].y) - 0.5);
		}
	}

	for(int it=0; it<40; it++){
		for(int i=0;i<nbp;i++){
			if(tdeg[i] <= 0) continue;
			double sum = 0;
			for(int k=0;k<nn[i];k++){
				if(!tagged[i*M+k]) continue;
				sum += w[nei[i*M+k]] + bb[i*M+k];
			}
			w[i] = sum / tdeg[i];
		}
	}
	for(int sweep=0; sweep<8; sweep++){
		for(int i=0;i<nbp;i++){
			for(int k=0;k<nn[i];k++){
				if(!tagged[i*M+k]) continue;
				int j = nei[i*M+k];
				if(j <= i) continue;
				double lim = 0.95 * d2[i*M+k];
				double diff = w[i] - w[j];
				if(diff > lim || diff < -lim){
					double mid = 0.5*(w[i] + w[j]);
					double h = 0.5 * lim;
					if(diff < 0) h = -h;
					w[i] = mid + h;
					w[j] = mid - h;
				}
			}
		}
	}
	double wmin = 0;
	for(int i=0;i<nbp;i++) if(w[i] < wmin) wmin = w[i];
	double wmax = 0;
	for(int i=0;i<nbp;i++){
		w[i] -= wmin;
		if(w[i] < 0) w[i] = 0;
		bp[i].w2 = w[i];
		if(w[i] > wmax) wmax = w[i];
	}
	if(MYID(simpar)==0){
		static int nlog = 0;
		if(nlog < 8 || (nlog % 50) == 0)
			fprintf(stderr, "[WSMOOTH] kappa=%g ncheck=%d maxw2=%g rmean=%g\n",
				kappa, ncheck, wmax, ncheck ? rsum/ncheck : 0);
		nlog++;
	}

	for(int iy=0; iy<my; iy++){
		int mp = 4000;
		Voro2D_Corner *vc = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		for(int ix=0; ix<mx; ix++){
			int np, nneigh;
			treevorork4particletype *p = find2DCellBP(simpar, ix, iy, &np);
			Voro2D_point *neighbors = find2DNeighboringBP(simpar, ix, iy, &nneigh);
			Voro2D_point *nw = (nneigh>0) ? (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh) : NULL;
			for(int k=0;k<nneigh;k++){
				treevorostressrk4particletype *jp = (treevorostressrk4particletype*)neighbors[k].bp;
				int jj = (int)(jp - bp);
				if(jj >= 0 && jj < nbp) neighbors[k].w2 = bp[jj].w2;
			}
			for(int i=0;i<np;i++){
				treevorork4particletype *ibp0 = p[i].bp;
				int ii = (int)((treevorostressrk4particletype*)ibp0 - bp);
				Voro2D_point center;
				center.x = p[i].x; center.y = p[i].y;
				center.indx = PINDX(p+i);
				center.csound = p[i].csound;
				center.w2 = (ii >= 0 && ii < nbp) ? bp[ii].w2 : p[i].w2;
				Voro2D_FindVC(&center, neighbors, nw, nneigh, vc, mp, boxsize);
				treevorork4particletype *ibp = p[i].bp;
				get2dAreaAvgNeighorPressure(ibp, vc, nw, (treevorork4particletype*)bp);
				if(ibp->volume > 1e-15){
					ibp->den = ibp->mass / ibp->volume;
					ibp->pressure = ibp->ie / ibp->volume * (Gamma - 1);
					if(ibp->pressure < 1e-6) ibp->pressure = 1e-6;
					ibp->csound = sqrt(Gamma * ibp->pressure / ibp->den);
				}
			}
			if(np>0) free(p);
			if(nneigh>0){ free(neighbors); if(nw) free(nw); }
		}
		free(vc);
	}
	free(nn); free(nei); free(flen); free(dd); free(d2);
	free(flag); free(w); free(V); free(bb); free(tagged); free(tdeg);
}

/* CPU stage-floor ledger (see the pressure loop of
 * updateDenW2Pressure2DBlend). Reset each RK4 step, printed in [RK4E]. */
static double gfs_stage_floor_l = 0;
static int gfs_stage_floor_n_l = 0;

void updateDenW2Pressure2DBlend(
		SimParameters *simpar,
		postype xmin, postype ymin, postype xmax, postype ymax,
		postype Gamma,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype)),
		postype Dtime
		){
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	int av_mode = GAS_AVMODE(simpar);
	postype nu_phys_val = GAS_VISCOSITY(simpar);
	int use_stress = (av_mode >= 1 || nu_phys_val > 0);

	postype cellsize;
	cellsize = BASICCELL_CELLWIDTH(simpar);
	/* The NN tree only supplies w2ceil for positive, adaptive weights.
	 * Kappa < 0 prescribes a fixed weight, and Kappa = 0 is pure Voronoi;
	 * neither scheme uses the nearest-neighbor ceiling. Avoid rebuilding this
	 * large tree on every RK4 stage when the weight is not adaptive. */
	if(GAS_Kappa(simpar) > 0 || gfs_dynw2_active || sedov_lagvol_on()){
#ifdef USE_CUDA
		det2d_dpqRK4_GPU(simpar, xmin, ymin, xmax, ymax,
			paddingAllTreeParticles, mkLinkedList2D);
#else
		det2d_dpqRK4(simpar, paddingAllTreeParticles);
#endif
	} else {
		static int dpq_skip_banner = 0;
		if(!dpq_skip_banner && MYID(simpar) == 0){
			fprintf(stderr, "[DPQ_SKIP] nearest-neighbor tree not needed for fixed/zero Kappa\n");
			dpq_skip_banner = 1;
		}
	}
	int i;
	if(sedov_lagvol_on()){
		static int lag_calls = 0;
		lag_calls++;
		int mx0 = ceil((xmax-xmin)/cellsize);
		int my0 = ceil((ymax-ymin)/cellsize);
		laguerre_volume_newton(simpar, xmin, ymin, xmax, ymax, boxsize, cellsize,
			mx0, my0, paddingAllTreeParticles, find2DNeighboringBP, find2DCellBP,
			mkLinkedList2D, Dtime, lag_vt_ready && (lag_calls % 2 == 0));
	} else for(i=0;i<nbp;i++){
		if(GAS_Kappa(simpar) <0) {
			bp[i].w2 = -GAS_Kappa(simpar);
		}
		else if (GAS_Kappa(simpar) >0 && !gfs_w2lin_active){
			bp[i].w2hydro = getw2forHydroParticle(simpar,(treevorork4particletype*)(bp+i),Dtime);
			applyW2Controls(simpar, (treevorork4particletype*)(bp+i), Dtime);
		}
	}
#ifdef GFS_MATERIAL_SEARCH_EXTENT
gfs_material_search_retry: ;
 if(gfs_material_search_extent(simpar,&xmin,&ymin,&xmax,&ymax,NULL)<0){
  gpu_geometry_trial_mark_failed();return;
 }
#endif
	int mx, my;
	BASICCELL_MX(simpar) = mx = ceil((xmax-xmin)/cellsize);
	BASICCELL_MY(simpar) = my = ceil((ymax-ymin)/cellsize);
	CellType *cells = (VORO_BASICCELL(simpar) = (CellType*)my_malloc(sizeof(CellType)*mx*my));
	mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax, paddingAllTreeParticles);

#ifdef TESS_BENCHMARK
	/* ---- Tess Benchmark: Incremental vs Sutherland-Hodgman on CPU ---- */
	{
		static int _bench_done = 0;
		if (!_bench_done && MYID(simpar) == 0) {
			_bench_done = 1;
			postype boxsize_b = BOXSIZE(simpar)/NX(simpar)*5;
			double vol_inc_sum = 0, vol_sh_sum = 0;
			int nf_inc_sum = 0, nf_sh_sum = 0;
			int nbp_b = nbp;
			int my_b = my, mx_b = mx;

			/* --- Pass 1: Incremental (Voro2D_FindVC) --- */
			double t0_inc = MPI_Wtime();
			for (int iy_b = 0; iy_b < my_b; iy_b++) {
				int mp_b = 1000;
				Voro2D_Corner *vc = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp_b);
				for (int ix_b = 0; ix_b < mx_b; ix_b++) {
					int np_b;
					treevorork4particletype *p_b = find2DCellBP(simpar, ix_b, iy_b, &np_b);
					int nn_b;
					Voro2D_point *neigh_b = find2DNeighboringBP(simpar, ix_b, iy_b, &nn_b);
					Voro2D_point *nw_b = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nn_b);
					for (int ii = 0; ii < np_b; ii++) {
						Voro2D_point ctr;
						ctr.x = p_b[ii].x; ctr.y = p_b[ii].y;
						ctr.indx = PINDX(p_b+ii);
						ctr.csound = p_b[ii].csound;
						ctr.w2 = p_b[ii].w2;
						int ip_b = Voro2D_FindVC(&ctr, neigh_b, nw_b, nn_b, vc, mp_b, boxsize_b);
						/* Count faces and accumulate volume */
						Voro2D_Corner *et = vc;
						int fc = 0;
						double vol_b = 0;
						do {
							if (et->status == Active) {
								Voro2D_Corner *et2 = et->upperlink;
								vol_b += et->x * et2->y - et->y * et2->x;
								fc++;
							}
							et = et->upperlink;
						} while (et != vc);
						vol_inc_sum += 0.5 * fabs(vol_b);
						nf_inc_sum += fc;
					}
					if (np_b > 0) free(p_b);
					if (nn_b > 0) { free(neigh_b); free(nw_b); }
				}
				free(vc);
			}
			double t1_inc = MPI_Wtime();

			/* --- Pass 2: Sutherland-Hodgman --- */
			double t0_sh = MPI_Wtime();
			for (int iy_b = 0; iy_b < my_b; iy_b++) {
				for (int ix_b = 0; ix_b < mx_b; ix_b++) {
					int np_b;
					treevorork4particletype *p_b = find2DCellBP(simpar, ix_b, iy_b, &np_b);
					int nn_b;
					Voro2D_point *neigh_b = find2DNeighboringBP(simpar, ix_b, iy_b, &nn_b);
					Voro2D_point *nw_b = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nn_b);
					for (int ii = 0; ii < np_b; ii++) {
						/* Copy & subtract center (relative coords, same as Voro2D_FindVC) */
						postype w2c = p_b[ii].w2;
						int j_b = 0;
						for (int k = 0; k < nn_b; k++) {
							if (neigh_b[k].indx != PINDX(p_b+ii)) {
								nw_b[j_b].x = neigh_b[k].x - p_b[ii].x;
								nw_b[j_b].y = neigh_b[k].y - p_b[ii].y;
								nw_b[j_b].dist2 = nw_b[j_b].x*nw_b[j_b].x + nw_b[j_b].y*nw_b[j_b].y;
								nw_b[j_b].w2 = neigh_b[k].w2;
								double dd = nw_b[j_b].dist2;
								double ww = (w2c - nw_b[j_b].w2)/dd;
								nw_b[j_b].drad2 = 0.25*dd*(1+ww)*(1+ww);
								j_b++;
							}
						}
						qsort(nw_b, j_b, sizeof(Voro2D_point), sort2Ddrad2);
						int nf_b;
						double vol_b = Voro2D_SutherlandHodgman_CPU(w2c, nw_b, j_b, boxsize_b, &nf_b);
						vol_sh_sum += vol_b;
						nf_sh_sum += nf_b;
					}
					if (np_b > 0) free(p_b);
					if (nn_b > 0) { free(neigh_b); free(nw_b); }
				}
			}
			double t1_sh = MPI_Wtime();

			double ms_inc = (t1_inc - t0_inc)*1e3;
			double ms_sh  = (t1_sh  - t0_sh )*1e3;
			fprintf(stderr, "[TESS BENCH] nbp=%d  Incremental=%.1f ms  S-H=%.1f ms  ratio=%.2fx\n",
				nbp_b, ms_inc, ms_sh, ms_inc/ms_sh);
			fprintf(stderr, "[TESS BENCH] faces: inc=%d sh=%d  vol: inc=%.6e sh=%.6e  vol_diff=%.2e\n",
				nf_inc_sum, nf_sh_sum, vol_inc_sum, vol_sh_sum, fabs(vol_inc_sum-vol_sh_sum));
		}
	}
#endif /* TESS_BENCHMARK */

#ifdef USE_CUDA
	size_t _fused_p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *_fused_real_base = (char*)VORORK4_TBP(simpar);
	char *_fused_pad_base  = (char*)VORORK4_TBPP(simpar);
	int _fused_npad = VORO_NPAD(simpar);
	int _fused_nthreads = 1;
#ifdef _OPENMP
	_fused_nthreads = omp_get_max_threads();
#endif

  if (GAS_GPU_ENABLED(simpar)) {
	/* === GPU Tessellation Path === */
	{
		GPUContext *gctx = gpu_get_context();
		int n_total = nbp + _fused_npad;

		/* Lazy init */
		if (!gctx->initialized) {
			int max_p = (int)(n_total * 1.2) + 1024;
			int max_f = max_p * 20;
			gpu_init(gctx, max_p, max_f, MYID(simpar));
		}

		/* Realloc if needed */
		if (n_total > gctx->max_particles) {
			gpu_free(gctx);
			int max_p = (int)(n_total * 1.2) + 1024;
			int max_f = max_p * 20;
			gpu_init(gctx, max_p, max_f, MYID(simpar));
		}

		double _tess_t0 = MPI_Wtime();
		static unsigned long long _tess_profile_call = 0;
		_tess_profile_call++;
		const char *_tess_profile_env = getenv("GFS_GPU_TESS_PROFILE");
		int _tess_profile = _tess_profile_env && atoi(_tess_profile_env) > 0;

		/* Build CellCSR from linked list */
		gpu_build_cell_csr(gctx, (void*)simpar, mx, my, _fused_p_size);
		double _tess_t_csr = _tess_profile ? MPI_Wtime() : 0.0;

		/* Fill SoA (particles + padding) */
		{
			size_t p_size = _fused_p_size;
			char *real_base = _fused_real_base;
			char *pad_base  = _fused_pad_base;
			ParticleSoA *h = &gctx->h_parts;
            const int pack_weight_active=gfs_weight_native_active();
            if(p_size!=sizeof(treevorostressrk4particletype) || (_fused_npad!=0&&!gfs_unified_periodic_mode()&&!gfs_native_periodic_weight_mode()) || NID(simpar)!=1){
                fprintf(stderr,"[WEIGHT_NATIVE] geometry requires explicit696-byte fully owned one-rank state\n");
                MPI_Abort(MPI_COMM(simpar),99);
            }
			h->n_total = n_total;
			int ii;
			for (ii = 0; ii < n_total; ii++) {
				char *raw;
				if (ii < nbp)
					raw = real_base + ii * p_size;
				else
					raw = pad_base + (ii - nbp) * p_size;
				treevorork4particletype *bpi = (treevorork4particletype *)raw;
				h->x[ii]    = bpi->x;    h->y[ii]    = bpi->y;
				h->vx[ii]   = bpi->vx;   h->vy[ii]   = bpi->vy;
				h->mass[ii] = bpi->mass;
                /* Same explicit state as the force refresh, before geometry. */
                const treevorostressrk4particletype *wp=(const void*)raw;
                h->weight_W[ii]=wp->weight.W;
                h->weight_U64[ii]=wp->weight_thermal.U;
                h->weight_volume64[ii]=wp->weight_thermal.V;
                h->weight_inertia[ii]=wp->weight.inertia;
                h->weight_rate[ii]=pack_weight_active?wp->weight.pi/wp->weight.inertia:0.;
				h->indx[ii] = (long long)PINDX(bpi);
				h->den[ii]      = bpi->den;
				h->pressure[ii] = bpi->pressure;
				h->csound[ii]   = bpi->csound;
				h->volume[ii]   = bpi->volume;
				h->ie[ii]       = bpi->ie;
				h->w2[ii]       = bpi->w2;
				h->w2old[ii]    = bpi->w2old;
				if (use_stress) {
					treevorostressrk4particletype *sbpi =
						(treevorostressrk4particletype *)raw;
					h->alpha_cd[ii] = sbpi->stress.alpha_cd;
					h->K[ii]        = sbpi->stress.K;
					h->E_inv_xx[ii] = sbpi->stress.E_inv_xx;
					h->E_inv_xy[ii] = sbpi->stress.E_inv_xy;
					h->E_inv_yx[ii] = sbpi->stress.E_inv_yx;
					h->E_inv_yy[ii] = sbpi->stress.E_inv_yy;
				}
			}
		}

		double _tess_t_pack = _tess_profile ? MPI_Wtime() : 0.0;
		double local_w2_max = 0.0;
		for (int ii = 0; ii < nbp; ii++)
			if ((double)gctx->h_parts.w2[ii] > local_w2_max)
				local_w2_max = (double)gctx->h_parts.w2[ii];
		double global_w2_max = 0.0;
		MPI_Allreduce(&local_w2_max, &global_w2_max, 1, MPI_DOUBLE, MPI_MAX,
			MPI_COMM(simpar));
		double _tess_t_weight = _tess_profile ? MPI_Wtime() : 0.0;

		/* Upload particles + cells to GPU */
		gctx->d_parts.n_total = n_total;
		gpu_upload_particles(gctx, n_total, use_stress);
        if(gfs_material_cylinder_mode()){
            const GfsCylinderMaterialSites*b=gfs_material_cylinder_sites(nbp,n_total,gctx->h_parts.indx);
            if(!b){fprintf(stderr,"[CYLINDER_MATERIAL] geometry sidecar mismatch\n");MPI_Abort(MPI_COMM(simpar),99);}
            gpu_upload_power_coordinate_lows(gctx,n_total,b->lowx,b->lowy);
        }
		gpu_upload_cells(gctx, mx * my, gctx->h_cells.n_entries);
		double _tess_t_upload = _tess_profile ? MPI_Wtime() : 0.0;

		postype OoA = VoroAccuracyOrder(simpar);

		/* Run GPU tessellation: tessellate + gradients + P/cs/stress + face CSR */
		gpu_tessellate_and_build_faces(gctx, nbp, mx, my,
			cellsize, xmin, ymin, boxsize, global_w2_max, OoA, av_mode, Gamma,
			nu_phys_val, GAS_PRANDTL(simpar), GAS_CDAMAX(simpar),
			GAS_GRADIENT_METHOD(simpar),
			GAS_ENTROPY_MODE(simpar), GAS_K_FLOOR(simpar));
		double _tess_t_gpu = _tess_profile ? MPI_Wtime() : 0.0;
		if (gpu_geometry_trial_active()) {
			int local_failed=gpu_geometry_trial_failed(),any_failed=0;
			MPI_Allreduce(&local_failed,&any_failed,1,MPI_INT,MPI_MAX,MPI_COMM(simpar));
			if (any_failed) {
#ifdef GFS_MATERIAL_SEARCH_EXTENT
                double deficit[4];
                int retry_search=NID(simpar)==1&&gpu_geometry_search_shortfall(deficit);
#endif
				gpu_geometry_trial_mark_failed();
				my_free(VORO_BASICCELL(simpar)); VORO_BASICCELL(simpar)=NULL;
				my_free(VORORK4_TBPP(simpar)); VORORK4_TBPP(simpar)=NULL;
				VORO_NPAD(simpar)=0;
#ifdef GFS_MATERIAL_SEARCH_EXTENT
                if(retry_search&&gfs_material_search_extent(simpar,&xmin,&ymin,&xmax,&ymax,deficit)>0){
                    gctx->tess_faces_on_device=0;
                    gpu_geometry_trial_begin();goto gfs_material_search_retry;
                }
#endif
				return;
			}
		}

		/* Complete near-side images are already supplied. Certify both solid
		 * exclusion and inactivity of the r=2R cutoff before publishing V.
		 * All SSP stages, endpoints and restart/ownership refreshes use this. */
		if(gfs_material_cylinder_mode()){
			int*status=malloc((size_t)nbp*sizeof(int)),failed=-1,reason=-1;
			double maximum_weight=-DBL_MAX;
			for(int ii=0;ii<nbp;ii++){
				double wi=gctx->h_parts.weight_W[ii];
				if(!isfinite(wi)){failed=ii;reason=4;break;}
				maximum_weight=fmax(maximum_weight,wi);
			}
			if(failed<0){
				if(!status||!gpu_material_cylinder_support_certificate(gctx,nbp,
				   CYL_CX(simpar),CYL_CY(simpar),CYL_R(simpar),maximum_weight,status))failed=0;
				else for(int ii=0;ii<nbp;ii++)if(status[ii]){failed=ii;reason=status[ii];break;}
			}
			free(status);
			if(failed>=0){
				fprintf(stderr,"[CYLINDER_SUPPORT] failed index=%d id=%lld reason=%d (1=tangent,2=center-cutoff,4=invalid)\n",
				 failed,(long long)gctx->h_parts.indx[failed],reason);
				gpu_geometry_trial_mark_failed();
				my_free(VORO_BASICCELL(simpar));VORO_BASICCELL(simpar)=NULL;
				my_free(VORORK4_TBPP(simpar));VORORK4_TBPP(simpar)=NULL;VORO_NPAD(simpar)=0;
				gctx->tess_faces_on_device=0;return;
			}
		}
		/* Download results back to host */
		gpu_download_tess_results(gctx, nbp, use_stress);
		double _tess_t_download = _tess_profile ? MPI_Wtime() : 0.0;

		/* Write back to AoS particle structs */
		gpu_writeback_tess_results((void*)simpar, gctx, nbp, use_stress);

		double _tess_t1 = MPI_Wtime();
		if (MYID(simpar) == 0) {
			fprintf(stderr, "[GPU tess] nbp=%d npad=%d faces=%d time=%.3f ms\n",
				nbp, _fused_npad, gctx->d_faces.n_faces_total,
				(_tess_t1 - _tess_t0) * 1000.0);
			if (_tess_profile && (_tess_profile_call <= 8 || _tess_profile_call % 1024 == 0)) {
				fprintf(stderr, "[GPU tess profile] call=%llu csr=%.3f pack=%.3f weight_mpi=%.3f upload=%.3f gpu=%.3f download=%.3f writeback=%.3f total=%.3f ms\n",
					_tess_profile_call,
					(_tess_t_csr - _tess_t0) * 1000.0,
					(_tess_t_pack - _tess_t_csr) * 1000.0,
					(_tess_t_weight - _tess_t_pack) * 1000.0,
					(_tess_t_upload - _tess_t_weight) * 1000.0,
					(_tess_t_gpu - _tess_t_upload) * 1000.0,
					(_tess_t_download - _tess_t_gpu) * 1000.0,
					(_tess_t1 - _tess_t_download) * 1000.0,
					(_tess_t1 - _tess_t0) * 1000.0);
			}
		}
	}

#ifdef GPU_TESS_COMPARE
	/* === GPU FACE COMPARE: download GPU FaceCSR, let CPU run, compare === */
	{
		static int _face_cmp_call = 0;
		_face_cmp_call++;
		GPUContext *_fcctx = gpu_get_context();
		int _fc_nfaces = _fcctx->d_faces.n_faces_total;

		/* Allocate host buffers for GPU face CSR */
		int *_gf_offset = NULL;
		double *_gf_c1x=NULL, *_gf_c1y=NULL, *_gf_c2x=NULL, *_gf_c2y=NULL;
		int *_gf_neigh=NULL, *_gf_kp=NULL, *_gf_km=NULL, *_gf_ghost=NULL;

		if (_face_cmp_call <= 2 && MYID(simpar) == 0) {
			_gf_offset = (int*)malloc((nbp+1)*sizeof(int));
			_gf_c1x = (double*)malloc(_fc_nfaces*sizeof(double));
			_gf_c1y = (double*)malloc(_fc_nfaces*sizeof(double));
			_gf_c2x = (double*)malloc(_fc_nfaces*sizeof(double));
			_gf_c2y = (double*)malloc(_fc_nfaces*sizeof(double));
			_gf_neigh = (int*)malloc(_fc_nfaces*sizeof(int));
			_gf_kp = (int*)malloc(_fc_nfaces*sizeof(int));
			_gf_km = (int*)malloc(_fc_nfaces*sizeof(int));
			_gf_ghost = (int*)malloc(_fc_nfaces*sizeof(int));
			gpu_download_face_csr(_fcctx, nbp, _fc_nfaces,
				_gf_offset, _gf_c1x, _gf_c1y, _gf_c2x, _gf_c2y,
				_gf_neigh, _gf_kp, _gf_km, _gf_ghost);
			fprintf(stderr, "[FACE_CMP] call=%d gpu_nfaces=%d\n", _face_cmp_call, _fc_nfaces);
		}
		/* Reset tess_faces_on_device so CPU fused path and force use CPU faces */
		_fcctx->tess_faces_on_device = 0;
#else
	/* GPU did tessellation + P/cs/stress + face CSR. Skip CPU path. */
	goto _gpu_tess_skip_cpu;
#endif

	/* Fused face extraction init (for CPU fallback path) */
	gpu_fused_begin(nbp, _fused_npad, _fused_p_size, _fused_nthreads,
	                _fused_real_base, _fused_pad_base);
  } /* end if (GAS_GPU_ENABLED) */
#endif

	int iy;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(iy=0;iy<my;iy++){
#ifdef USE_CUDA
		int _fused_tid = 0;
#ifdef _OPENMP
		_fused_tid = omp_get_thread_num();
#endif
#endif
		int mp=4000;
		Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		int ix;
		for(ix=0;ix<mx;ix++){
			int np;
			treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
			int nneigh;
			Voro2D_point *neighbors = find2DNeighboringBP(simpar,ix,iy,&nneigh);
			Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
			int i;
			for(i=0;i<np;i++){
				Voro2D_point center;
				center.x = p[i].x;
				center.y = p[i].y;
				center.indx = PINDX(p+i);
				center.csound = p[i].csound;
				center.w2 = p[i].w2;

				int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
				treevorork4particletype *ibp_rk4 = p[i].bp;
				treevorostressrk4particletype *ibp = (treevorostressrk4particletype*)ibp_rk4;
				get2dAreaAvgNeighorPressure(ibp_rk4, vorocorner, neighwork, (treevorork4particletype*)bp);
				ibp_rk4->den = ibp_rk4->mass/ibp_rk4->volume;
				if(sedov_lagvol_on() && lag_vt_ready){
					size_t id = (size_t)PINDX(ibp_rk4);
					if(id < lag_vt_cap && lag_vt[id] > 0){
						ibp_rk4->volume = (postype)lag_vt[id];
						ibp_rk4->den = ibp_rk4->mass / ibp_rk4->volume;
					}
				}

#ifdef USE_CUDA
				/* Fallback face extraction when use_stress==false (no gradient traversal).
				   When use_stress==true, extraction is piggybacked on the gradient loop below. */
				if(!use_stress){
					int _fi = gpu_ptr_to_soa_index(ibp_rk4, _fused_real_base,
					            _fused_pad_base, nbp, _fused_npad, _fused_p_size);
					if(_fi >= 0 && _fi < nbp){
						Voro2D_Corner *_et = vorocorner;
						do {
							if(_et->upperrelated >= 0){
								Voro2D_Corner *_et2 = _et->upperlink;
								void *_jptr = neighwork[_et->upperrelated].bp;
								int _fj = gpu_ptr_to_soa_index(_jptr, _fused_real_base,
								            _fused_pad_base, nbp, _fused_npad, _fused_p_size);
								int _ghost = (PINDX((treevorork4particletype*)_jptr) == MAX_INDEX);
								int _fkp = -1, _fkm = -1;
								if(_et2->upperrelated >= 0)
									_fkp = gpu_ptr_to_soa_index(neighwork[_et2->upperrelated].bp,
									         _fused_real_base, _fused_pad_base, nbp, _fused_npad, _fused_p_size);
								if(_et->lowerrelated >= 0)
									_fkm = gpu_ptr_to_soa_index(neighwork[_et->lowerrelated].bp,
									         _fused_real_base, _fused_pad_base, nbp, _fused_npad, _fused_p_size);
								gpu_fused_add_face(_fused_tid, _fi,
									_et->x, _et->y, _et2->x, _et2->y,
									_fj, _fkp, _fkm, _ghost);
							}
							_et = _et->upperlink;
						} while(_et != vorocorner);
					}
				}
#endif

				/* Compute cell-averaged gradients via Green-Gauss:
				 *   ⟨∇Q⟩_i = (1/V_i) Σ_faces Q_face·dS
				 * Face-averaged values use M(n,m) stencil.
				 * Computes: ∇⊗v (velocity gradient), ∇P (MUSCL), ∇ρ (Arepo MUSCL).
				 *
				 * For av_mode==5, a second pass computes per-cell Arepo-style
				 * (Springel 2010, Barth-Jespersen) TVD slope limiter alpha_i
				 * for each of {rho, vx, vy, P} over ALL faces of cell i, and
				 * rescales the stored gradients in-place so that the MUSCL
				 * reconstruction at any face cannot create a new extremum
				 * relative to the cell-averaged values of i's neighbors.
				 * Other av_modes use unlimited gradients (for NS stress). */
				if(use_stress){
					int use_lsf = (GAS_GRADIENT_METHOD(simpar) == 1);
					/* Green-Gauss accumulators */
					postype sum_gUxx=0, sum_gUxy=0, sum_gUyx=0, sum_gUyy=0;
					postype sum_dPdx=0, sum_dPdy=0;
					postype sum_dRhodx=0, sum_dRhody=0;
					/* LSF (Pakmor 2016) accumulators: 2x2 normal-equation matrix
					 * M = Σ w (Δr Δr^T), and per-quantity RHS b_Q = Σ w Δr ΔQ.
					 * Weight w = A_face / |Δr|^2 (face-area-weighted). */
					postype Mxx=0, Mxy=0, Myy=0;
					postype bxVx=0, byVx=0, bxVy=0, byVy=0;
					postype bxP=0,  byP=0,  bxR=0,  byR=0;
					/* Hyperviscosity Pass 1: lap_v_i = (1/V_i) Σ A_ij (v_j-v_i)/d_ij
					 * Real-neighbor faces only; ghost mirrors excluded. */
					postype sum_lap_vx=0, sum_lap_vy=0;
					postype OoA = VoroAccuracyOrder(simpar);
					Voro2D_Corner *tmp = vorocorner;
					do {
						if(tmp->upperrelated >= 0){
							treevorostressrk4particletype *jbp = (treevorostressrk4particletype*)(neighwork[tmp->upperrelated].bp);
							int jbp_grad_ghost = (PINDX((treevorork4particletype*)jbp) == MAX_INDEX);
							Voro2D_Corner *tmp2 = tmp->upperlink;
							/* Face area vector dS (outward normal * area) */
							postype dSx = tmp2->y - tmp->y;
							postype dSy = -(tmp2->x - tmp->x);

							/* Laguerre-aware face interpolation weight */
							postype dx_ij = jbp->x - ibp->x;
							postype dy_ij = jbp->y - ibp->y;
							postype d2_ij = dx_ij*dx_ij + dy_ij*dy_ij;

							/* Hyperviscosity Pass 1: accumulate (v_j-v_i) weighted
							 * by A_face/d_ij; ghost faces excluded. */
							if(!jbp_grad_ghost && d2_ij > 0){
								postype d_ij = sqrt(d2_ij);
								postype A_face_lap = sqrt(dSx*dSx + dSy*dSy);
								postype invd_lap = A_face_lap / d_ij;
								sum_lap_vx += invd_lap * (jbp->vx - ibp->vx);
								sum_lap_vy += invd_lap * (jbp->vy - ibp->vy);
							}

							if(use_lsf){
								/* Pakmor 2016 LSF: weight = A_face / |Δr|^2 */
								postype A_face = sqrt(dSx*dSx + dSy*dSy);
								postype w = (d2_ij > 0) ? A_face / d2_ij : 0.0;
								postype dvx = jbp->vx - ibp->vx;
								postype dvy = jbp->vy - ibp->vy;
								postype dP  = jbp->pressure - ibp->pressure;
								postype dR  = jbp->den - ibp->den;
								Mxx += w*dx_ij*dx_ij; Mxy += w*dx_ij*dy_ij; Myy += w*dy_ij*dy_ij;
								bxVx += w*dx_ij*dvx; byVx += w*dy_ij*dvx;
								bxVy += w*dx_ij*dvy; byVy += w*dy_ij*dvy;
								bxP  += w*dx_ij*dP;  byP  += w*dy_ij*dP;
								bxR  += w*dx_ij*dR;  byR  += w*dy_ij*dR;
							} else {
								postype wfrac = (d2_ij > 0) ?
									0.5 + 0.5*(ibp_rk4->w2 - ((treevorork4particletype*)jbp)->w2)/d2_ij : 0.5;

								postype vx_face, vy_face, P_face, Rho_face;
								if(jbp_grad_ghost){
									/* Wall ghost: simple weighted average */
									vx_face = ibp->vx + wfrac*(jbp->vx - ibp->vx);
									vy_face = ibp->vy + wfrac*(jbp->vy - ibp->vy);
									P_face  = ibp->pressure + wfrac*(jbp->pressure - ibp->pressure);
									Rho_face= ibp->den + wfrac*(jbp->den - ibp->den);
								} else if(OoA > 0 && (tmp->upperlink)->upperrelated >= 0 && tmp->lowerrelated >= 0){
									/* M(n,m) 4-point stencil: face-averaged value */
									treevorostressrk4particletype *kp = (treevorostressrk4particletype*)(neighwork[(tmp->upperlink)->upperrelated].bp);
									treevorostressrk4particletype *km = (treevorostressrk4particletype*)(neighwork[tmp->lowerrelated].bp);
									postype OoA3 = OoA/3.;
									vx_face = ibp->vx + wfrac*(jbp->vx - ibp->vx)
									        + OoA3*(kp->vx + km->vx - ibp->vx - jbp->vx);
									vy_face = ibp->vy + wfrac*(jbp->vy - ibp->vy)
									        + OoA3*(kp->vy + km->vy - ibp->vy - jbp->vy);
									P_face  = ibp->pressure + wfrac*(jbp->pressure - ibp->pressure)
									        + OoA3*(kp->pressure + km->pressure - ibp->pressure - jbp->pressure);
									Rho_face= ibp->den + wfrac*(jbp->den - ibp->den)
									        + OoA3*(kp->den + km->den - ibp->den - jbp->den);
								} else {
									vx_face = ibp->vx + wfrac*(jbp->vx - ibp->vx);
									vy_face = ibp->vy + wfrac*(jbp->vy - ibp->vy);
									P_face  = ibp->pressure + wfrac*(jbp->pressure - ibp->pressure);
									Rho_face= ibp->den + wfrac*(jbp->den - ibp->den);
								}

								/* Accumulate Green-Gauss: ∮ Q_face · dS */
								sum_gUxx += vx_face * dSx;
								sum_gUxy += vx_face * dSy;
								sum_gUyx += vy_face * dSx;
								sum_gUyy += vy_face * dSy;
								sum_dPdx += P_face * dSx;
								sum_dPdy += P_face * dSy;
								sum_dRhodx += Rho_face * dSx;
								sum_dRhody += Rho_face * dSy;
							}

#ifdef USE_CUDA
							/* Fused CSR face extraction (piggyback on gradient traversal).
							 * Guard: only when GPU is enabled at runtime — the fused buffers
							 * are only initialized via gpu_fused_begin inside the
							 * GAS_GPU_ENABLED branch above. */
							if(GAS_GPU_ENABLED(simpar)){
								int _fi = gpu_ptr_to_soa_index(ibp_rk4, _fused_real_base,
								            _fused_pad_base, nbp, _fused_npad, _fused_p_size);
								if(_fi >= 0 && _fi < nbp){
									int _fj = gpu_ptr_to_soa_index((void*)jbp, _fused_real_base,
									            _fused_pad_base, nbp, _fused_npad, _fused_p_size);
									int _fkp = -1, _fkm = -1;
									if(tmp2->upperrelated >= 0)
										_fkp = gpu_ptr_to_soa_index(neighwork[tmp2->upperrelated].bp,
										         _fused_real_base, _fused_pad_base, nbp, _fused_npad, _fused_p_size);
									if(tmp->lowerrelated >= 0)
										_fkm = gpu_ptr_to_soa_index(neighwork[tmp->lowerrelated].bp,
										         _fused_real_base, _fused_pad_base, nbp, _fused_npad, _fused_p_size);
									gpu_fused_add_face(_fused_tid, _fi,
										tmp->x, tmp->y, tmp2->x, tmp2->y,
										_fj, _fkp, _fkm, jbp_grad_ghost);
								}
							}
#endif
						}
						tmp = tmp->upperlink;
					} while(tmp != vorocorner);

					if(use_lsf){
						postype det = Mxx*Myy - Mxy*Mxy;
						if(fabs(det) > 1e-30){
							postype invDet = 1.0/det;
							ibp->stress.gUxx   = ( Myy*bxVx - Mxy*byVx) * invDet;
							ibp->stress.gUxy   = (-Mxy*bxVx + Mxx*byVx) * invDet;
							ibp->stress.gUyx   = ( Myy*bxVy - Mxy*byVy) * invDet;
							ibp->stress.gUyy   = (-Mxy*bxVy + Mxx*byVy) * invDet;
							ibp->stress.dPdx   = ( Myy*bxP  - Mxy*byP ) * invDet;
							ibp->stress.dPdy   = (-Mxy*bxP  + Mxx*byP ) * invDet;
							ibp->stress.dRhodx = ( Myy*bxR  - Mxy*byR ) * invDet;
							ibp->stress.dRhody = (-Mxy*bxR  + Mxx*byR ) * invDet;
						} else {
							ibp->stress.gUxx = ibp->stress.gUxy = 0;
							ibp->stress.gUyx = ibp->stress.gUyy = 0;
							ibp->stress.dPdx = ibp->stress.dPdy = 0;
							ibp->stress.dRhodx = ibp->stress.dRhody = 0;
						}
						ibp->stress.divv = ibp->stress.gUxx + ibp->stress.gUyy;
					} else {
						postype invVol = 1.0/ibp_rk4->volume;
						ibp->stress.gUxx = sum_gUxx * invVol;
						ibp->stress.gUxy = sum_gUxy * invVol;
						ibp->stress.gUyx = sum_gUyx * invVol;
						ibp->stress.gUyy = sum_gUyy * invVol;
						ibp->stress.divv = ibp->stress.gUxx + ibp->stress.gUyy;
						ibp->stress.dPdx = sum_dPdx * invVol;
						ibp->stress.dPdy = sum_dPdy * invVol;
						ibp->stress.dRhodx = sum_dRhodx * invVol;
						ibp->stress.dRhody = sum_dRhody * invVol;
					}

					/* Hyperviscosity Pass 1 finalize: divide by V_i */
					{
						postype invVol_lap = 1.0/ibp_rk4->volume;
						ibp->stress.lap_vx = sum_lap_vx * invVol_lap;
						ibp->stress.lap_vy = sum_lap_vy * invVol_lap;
					}

					/* ====== Springel 2010 TVD slope limiter (av_mode==5) ======
					 * Pass A: find min/max of {rho, vx, vy, P} over all real
					 *         neighbors of cell i (wall ghosts excluded).
					 * Pass B: for each face centroid x_f, compute trial delta =
					 *         grad Q . (x_f - x_i) and tighten alpha_Q so the
					 *         reconstructed value Q_i + alpha_Q*delta stays in
					 *         [Q_min, Q_max].  Finally rescale the stored
					 *         gradients in-place. */
					if(av_mode == 5){
						postype rho_i = ibp->den, vx_i = ibp->vx, vy_i = ibp->vy, P_i = ibp->pressure;
						postype rho_max=rho_i, rho_min=rho_i;
						postype vx_max=vx_i, vx_min=vx_i;
						postype vy_max=vy_i, vy_min=vy_i;
						postype P_max=P_i, P_min=P_i;
						Voro2D_Corner *tmpA = vorocorner;
						do {
							if(tmpA->upperrelated >= 0){
								treevorostressrk4particletype *jL = (treevorostressrk4particletype*)(neighwork[tmpA->upperrelated].bp);
								int ghostL = (PINDX((treevorork4particletype*)jL) == MAX_INDEX);
								if(!ghostL){
									if(jL->den      > rho_max) rho_max = jL->den;
									if(jL->den      < rho_min) rho_min = jL->den;
									if(jL->vx       > vx_max)  vx_max  = jL->vx;
									if(jL->vx       < vx_min)  vx_min  = jL->vx;
									if(jL->vy       > vy_max)  vy_max  = jL->vy;
									if(jL->vy       < vy_min)  vy_min  = jL->vy;
									if(jL->pressure > P_max)   P_max   = jL->pressure;
									if(jL->pressure < P_min)   P_min   = jL->pressure;
								}
							}
							tmpA = tmpA->upperlink;
						} while(tmpA != vorocorner);

						postype alpha_rho=1.0, alpha_vx=1.0, alpha_vy=1.0, alpha_P=1.0;
						Voro2D_Corner *tmpB = vorocorner;
						do {
							if(tmpB->upperrelated >= 0){
								Voro2D_Corner *tmpB2 = tmpB->upperlink;
								/* tmpB->x,tmpB->y are already RELATIVE to ibp
								   (Voro2D_FindVC uses Vec2DSub), so the face
								   midpoint IS the displacement from cell center. */
								postype dxf = 0.5*(tmpB->x + tmpB2->x);
								postype dyf = 0.5*(tmpB->y + tmpB2->y);

								postype drhoF = ibp->stress.dRhodx*dxf + ibp->stress.dRhody*dyf;
								postype dvxF  = ibp->stress.gUxx*dxf + ibp->stress.gUxy*dyf;
								postype dvyF  = ibp->stress.gUyx*dxf + ibp->stress.gUyy*dyf;
								postype dPF   = ibp->stress.dPdx*dxf + ibp->stress.dPdy*dyf;

								#define TVD_LIMIT(alpha, delta, Vi, Vmax, Vmin) do { \
									if(delta > 1e-30){ \
										postype r = (Vmax - Vi)/delta; \
										if(r < 0) r = 0; \
										if(r < alpha) alpha = r; \
									} else if(delta < -1e-30){ \
										postype r = (Vmin - Vi)/delta; \
										if(r < 0) r = 0; \
										if(r < alpha) alpha = r; \
									} \
								} while(0)

								TVD_LIMIT(alpha_rho, drhoF, rho_i, rho_max, rho_min);
								TVD_LIMIT(alpha_vx,  dvxF,  vx_i,  vx_max,  vx_min);
								TVD_LIMIT(alpha_vy,  dvyF,  vy_i,  vy_max,  vy_min);
								TVD_LIMIT(alpha_P,   dPF,   P_i,   P_max,   P_min);
								#undef TVD_LIMIT
							}
							tmpB = tmpB->upperlink;
						} while(tmpB != vorocorner);

						/* Apply limiter in-place (safe: av_mode==5 does not use
						   stress.gUxx/gUxy/... for NS stress computation). */
						ibp->stress.dRhodx *= alpha_rho;
						ibp->stress.dRhody *= alpha_rho;
						const char *velocity_env = getenv("GFS_VELOCITY_LIMITER");
						if(velocity_env && atoi(velocity_env) > 0){
							int nsample = 0;
							Voro2D_Corner *tv = vorocorner;
							do {
								if(tv->upperrelated >= 0 &&
								   PINDX((treevorork4particletype*)neighwork[tv->upperrelated].bp) != MAX_INDEX) nsample++;
								tv = tv->upperlink;
							} while(tv != vorocorner);
							/* Exact size: CPU polygons have no CUDA corner cap. */
							double *samples = malloc((size_t)(nsample ? nsample : 1)*4*sizeof(double));
							if(!samples){ fprintf(stderr,"[VELOCITY_LIMITER] allocation failed\n"); abort(); }
							double *sx=samples, *sy=sx+nsample, *svx=sy+nsample, *svy=svx+nsample;
							int k = 0;
							double input_scale = hypot(ibp->vx,ibp->vy);
							tv = vorocorner;
							do {
								if(tv->upperrelated >= 0){
									treevorostressrk4particletype *qv =
									    (treevorostressrk4particletype*)neighwork[tv->upperrelated].bp;
									if(PINDX((treevorork4particletype*)qv) != MAX_INDEX){
										sx[k]=qv->x-ibp->x; sy[k]=qv->y-ibp->y;
										svx[k]=qv->vx-ibp->vx; svy[k]=qv->vy-ibp->vy; k++;
										input_scale=fmax(input_scale,hypot(qv->vx,qv->vy));
									}
								}
								tv=tv->upperlink;
							} while(tv != vorocorner);
							double av = gfs_velocity_midpoint_alpha(nsample,sx,sy,svx,svy,
							    ibp->stress.gUxx,ibp->stress.gUxy,ibp->stress.gUyx,ibp->stress.gUyy,
							    gfs_velocity_matrix_condition(Mxx,Mxy,Myy),input_scale);
							if(!(av >= 0)){ fprintf(stderr,"[VELOCITY_LIMITER] invalid or ill-conditioned LSF fit\n"); abort(); }
							ibp->stress.gUxx *= av; ibp->stress.gUxy *= av;
							ibp->stress.gUyx *= av; ibp->stress.gUyy *= av;
							free(samples);
						} else {
							ibp->stress.gUxx *= alpha_vx; ibp->stress.gUxy *= alpha_vx;
							ibp->stress.gUyx *= alpha_vy; ibp->stress.gUyy *= alpha_vy;
						}
						ibp->stress.dPdx   *= alpha_P;
						ibp->stress.dPdy   *= alpha_P;
					}
				}
			}
			if(np>0) free(p);
			if(nneigh>0) {
				free(neighbors); free(neighwork);
			}
		}
		free(vorocorner);
	}

	/* Update pressure, csound, and NS stress tensor */
	int entropy_mode = GAS_ENTROPY_MODE(simpar);
	postype K_floor = GAS_K_FLOOR(simpar);
	double de_eta_stage = gfs_dual_energy_eta();
	for(i=0;i<nbp;i++){
		if(entropy_mode == 1){
			/* P recovered from entropy variable K = P/rho^gamma.
			 * Bounded by mass conservation -> structurally avoids ie heating runaway. */
			if(bp[i].stress.K < K_floor) bp[i].stress.K = K_floor;
			bp[i].pressure = bp[i].stress.K * pow((double)bp[i].den, (double)Gamma);
			bp[i].ie = bp[i].pressure * bp[i].volume / (Gamma-1);
		} else {
			bp[i].pressure = bp[i].ie/bp[i].volume*(Gamma-1);
			if(bp[i].pressure <= 0){
				double ie_before = (double)bp[i].ie;
				/* GFS_DUAL_ENERGY: the adiabatic value, not 1e-6. */
				if(de_eta_stage > 0 && bp[i].stress.K > 0 && bp[i].den > 0)
					bp[i].pressure = bp[i].stress.K * pow((double)bp[i].den, (double)Gamma);
				else
					bp[i].pressure = 1e-6;
				bp[i].ie = bp[i].pressure * bp[i].volume / (Gamma-1);
				/* Stage floor. This reset stays in the final ie (the RK4
				 * combination undoes the k's, not the reset), so it is an
				 * energy source. Booked in [RK4E] as sfl_cum. Local cells
				 * only; the ghosts are copies. */
				if(i < VORO_NP(simpar)){
					gfs_stage_floor_l += (double)bp[i].ie - ie_before;
					gfs_stage_floor_n_l++;
				}
			}
		}
		bp[i].csound = sqrt(Gamma*bp[i].pressure/bp[i].den);

		/* Deviatoric NS stress convention: τ_code = -ν ρ S_dev
		   with S_dev = ∇v + ∇v^T - (2/d)·(∇·v) I.
		   We use d = 3 (3D slab / quasi-3D) — the (2/3)·divv trace
		   subtraction treats the 2D plane as a slab of a 3D fluid with
		   ∂_z = 0.  For truly 2D Navier-Stokes (d = 2) the coefficient
		   would be (2/2)·divv = divv.  Impact on nearly-incompressible
		   KH (divv ≈ 0) is negligible; for compressible RT/Sod-2D it
		   matters at the ~ν·divv level.  Do NOT change without
		   updating the documented convention in Docs/cfd_comp.tex.

		   Sign: τ_code is defined with the opposite sign of the
		   physical τ_NS so that the force loop accumulates +τ_NS·dS
		   (viscosity damps shear) via tau_dot_dS = -(τ_code·dS). */
		if(av_mode == 0 && nu_phys_val > 0){
			/* av_mode=0 + nu_phys: NS stress with fixed nu = nu_phys (no CD10) */
			postype divv = bp[i].stress.divv;
			bp[i].stress.tauxx = -nu_phys_val * bp[i].den * (2.0*bp[i].stress.gUxx - (2.0/3.0)*divv);
			bp[i].stress.tauxy = -nu_phys_val * bp[i].den * (bp[i].stress.gUxy + bp[i].stress.gUyx);
			bp[i].stress.tauyy = -nu_phys_val * bp[i].den * (2.0*bp[i].stress.gUyy - (2.0/3.0)*divv);
		} else if(av_mode == 1){
			/* NS-stress uses ONLY physical viscosity. CD10 enters as viscous *pressure*
			 * Π_CD10 = ½ α vsig ρ̄ (-Δv_n) in the face loop, not as NS-stress traction.
			 * Old form ν = max(nu_phys, α_CD·h·c_s) injected 1/Nx via h=sqrt(V), which
			 * combined with 1/m ~ Nx² in dK to drive K-runaway at Nx≥256. Matches
			 * av_mode>=2 design intent (CD10 as viscous pressure). */
			postype nu_phys = GAS_VISCOSITY(simpar);
			postype nu = (nu_phys > 0) ? nu_phys : 0;
			postype divv = bp[i].stress.divv;
			bp[i].stress.tauxx = -nu * bp[i].den * (2.0*bp[i].stress.gUxx - (2.0/3.0)*divv);
			bp[i].stress.tauxy = -nu * bp[i].den * (bp[i].stress.gUxy + bp[i].stress.gUyx);
			bp[i].stress.tauyy = -nu * bp[i].den * (2.0*bp[i].stress.gUyy - (2.0/3.0)*divv);
		} else if(av_mode >= 2){
			/* Design intent — NOT a bug.  av_mode>=2 uses CD10 (α_CD)
			   as the dissipation mechanism in three places:
			     (a) blend factor f_pq = α_max/cd_amax (getAccVoro2DBlend)
			     (b) HLLC viscous pressure Π_CD10 = ½α vsig ρ̄ (-Δv_n)
			     (c) weight (1-f_pq) for M(n,m) path
			   NS stress would double-count α_CD dissipation, so τ is
			   intentionally zeroed here as defensive cleanup.  The
			   force loop gate at getAccVoro2DBlend already excludes
			   av_mode>=2 from applying tau_dot_dS — this zeroing is
			   redundant with that gate but guards against stale reads
			   from diagnostics. */
			bp[i].stress.tauxx = 0;
			bp[i].stress.tauxy = 0;
			bp[i].stress.tauyy = 0;
		}
	}

	sedov_wsmooth_apply(simpar, xmin, ymin, xmax, ymax, boxsize, cellsize, mx, my,
		find2DNeighboringBP, find2DCellBP, Gamma);

#ifdef GPU_TESS_COMPARE
	/* === Compare GPU face CSR vs CPU fused face CSR === */
	if (_face_cmp_call <= 2 && MYID(simpar) == 0 && _gf_offset) {
		/* CPU fused faces are now in gpu_get_context()->h_faces */
		FaceCSR *cf = &_fcctx->h_faces;
		int cpu_nfaces = cf->n_faces_total;
		fprintf(stderr, "[FACE_CMP] cpu_nfaces=%d gpu_nfaces=%d\n", cpu_nfaces, _fc_nfaces);

		/* Compare per-particle face counts */
		int count_mismatch = 0, first_mm = -1;
		for(int ii=0; ii<nbp; ii++){
			int gpu_fc = _gf_offset[ii+1] - _gf_offset[ii];
			int cpu_fc = cf->face_offset[ii+1] - cf->face_offset[ii];
			if(gpu_fc != cpu_fc){
				if(first_mm < 0) first_mm = ii;
				count_mismatch++;
			}
		}
		fprintf(stderr, "[FACE_CMP] face_count_mismatch=%d (of %d particles) first=%d\n",
			count_mismatch, nbp, first_mm);

		/* For each particle, compare faces by matching neighbor_idx */
		int n_neigh_err=0, n_kp_err=0, n_km_err=0, n_ghost_err=0;
		int n_c1_err=0, n_c2_err=0;
		int first_neigh_err=-1;
		for(int ii=0; ii<nbp && ii<nbp; ii++){
			int gbase = _gf_offset[ii], gend = _gf_offset[ii+1];
			int cbase = cf->face_offset[ii], cend = cf->face_offset[ii+1];
			if(gend - gbase != cend - cbase) continue; /* skip count mismatches */
			int nf = gend - gbase;
			/* Match GPU faces to CPU faces by neighbor_idx */
			for(int gf=0; gf<nf; gf++){
				int gn = _gf_neigh[gbase+gf];
				/* Find matching CPU face */
				int found = 0;
				for(int cf2=0; cf2<nf; cf2++){
					if(cf->neighbor_idx[cbase+cf2] == gn){
						found = 1;
						int gi = gbase+gf, ci = cbase+cf2;
						/* Compare kp/km */
						if(_gf_kp[gi] != cf->kp_idx[ci]) n_kp_err++;
						if(_gf_km[gi] != cf->km_idx[ci]) n_km_err++;
						if(_gf_ghost[gi] != cf->is_ghost[ci]) n_ghost_err++;
						/* Compare corners (relative, should be close) */
						double dc1 = fabs(_gf_c1x[gi]-cf->c1x[ci])+fabs(_gf_c1y[gi]-cf->c1y[ci]);
						double dc2 = fabs(_gf_c2x[gi]-cf->c2x[ci])+fabs(_gf_c2y[gi]-cf->c2y[ci]);
						if(dc1 > 1e-10) n_c1_err++;
						if(dc2 > 1e-10) n_c2_err++;
						/* Print first few errors */
						if(n_kp_err+n_km_err<=5 && (_gf_kp[gi]!=cf->kp_idx[ci] || _gf_km[gi]!=cf->km_idx[ci])){
							fprintf(stderr, "[FACE_CMP] i=%d neigh=%d: gpu_kp=%d cpu_kp=%d gpu_km=%d cpu_km=%d\n",
								ii, gn, _gf_kp[gi], cf->kp_idx[ci], _gf_km[gi], cf->km_idx[ci]);
						}
						if(n_c1_err+n_c2_err<=3 && (dc1>1e-10 || dc2>1e-10)){
							fprintf(stderr, "[FACE_CMP] i=%d neigh=%d: corner err dc1=%g dc2=%g\n"
								"  gpu c1=(%g,%g) c2=(%g,%g)\n  cpu c1=(%g,%g) c2=(%g,%g)\n",
								ii, gn, dc1, dc2,
								_gf_c1x[gi],_gf_c1y[gi],_gf_c2x[gi],_gf_c2y[gi],
								cf->c1x[ci],cf->c1y[ci],cf->c2x[ci],cf->c2y[ci]);
						}
						break;
					}
				}
				if(!found){
					n_neigh_err++;
					if(first_neigh_err<0) first_neigh_err = ii;
				}
			}
		}
		fprintf(stderr, "[FACE_CMP] neigh_unmatched=%d kp_err=%d km_err=%d ghost_err=%d c1_err=%d c2_err=%d\n",
			n_neigh_err, n_kp_err, n_km_err, n_ghost_err, n_c1_err, n_c2_err);
		if(first_neigh_err>=0)
			fprintf(stderr, "[FACE_CMP] first_neigh_unmatched at particle %d\n", first_neigh_err);

		/* Print first particle's faces for eyeball check */
		if(nbp > 0){
			int gbase = _gf_offset[0], gend = _gf_offset[1];
			int cbase = cf->face_offset[0], cend = cf->face_offset[1];
			fprintf(stderr, "[FACE_CMP] particle 0: gpu_nf=%d cpu_nf=%d\n", gend-gbase, cend-cbase);
			for(int f=gbase;f<gend && f<gbase+4;f++)
				fprintf(stderr, "[FACE_CMP]   gpu f=%d: neigh=%d kp=%d km=%d ghost=%d c1=(%g,%g) c2=(%g,%g)\n",
					f-gbase, _gf_neigh[f], _gf_kp[f], _gf_km[f], _gf_ghost[f],
					_gf_c1x[f], _gf_c1y[f], _gf_c2x[f], _gf_c2y[f]);
			for(int f=cbase;f<cend && f<cbase+4;f++)
				fprintf(stderr, "[FACE_CMP]   cpu f=%d: neigh=%d kp=%d km=%d ghost=%d c1=(%g,%g) c2=(%g,%g)\n",
					f-cbase, cf->neighbor_idx[f], cf->kp_idx[f], cf->km_idx[f], cf->is_ghost[f],
					cf->c1x[f], cf->c1y[f], cf->c2x[f], cf->c2y[f]);
		}

		free(_gf_offset); free(_gf_c1x); free(_gf_c1y); free(_gf_c2x); free(_gf_c2y);
		free(_gf_neigh); free(_gf_kp); free(_gf_km); free(_gf_ghost);
	}
	} /* close GPU_TESS_COMPARE block */
#endif

#ifdef USE_CUDA
_gpu_tess_skip_cpu:
#endif
	my_free(VORO_BASICCELL(simpar));
#ifdef USE_CUDA
	if (GAS_GPU_ENABLED(simpar)) {
		if (!gpu_get_context()->tess_faces_on_device) {
			gpu_fused_end();
		}
		/* Keep VORORK4_TBPP alive — GPU wrapper will free it after SoA fill */
	} else {
		my_free(VORORK4_TBPP(simpar));
	}
#else
	my_free(VORORK4_TBPP(simpar));
#endif
}

/* ================================================================
 *  LagMFM helpers (av_mode=4): Wendland C2 kernel (2D) + 2x2 inverse
 *  Used by meshless path: kernel density, gradients, effective faces.
 *  Kernel support: r < 2h (q = r/h in [0,2])
 * ================================================================ */
static inline postype mfm_W_wendland2d(postype r, postype h)
{
	/* 2D Wendland C2 kernel, compact support 2h, normalization 7/(4 pi h^2). */
	if(h <= 0) return 0;
	postype q = r / h;
	if(q >= 2.0) return 0;
	postype one_minus_half_q = 1.0 - 0.5*q;
	postype t2 = one_minus_half_q*one_minus_half_q;
	postype t4 = t2*t2;
	return (7.0/(4.0*M_PI*h*h)) * t4 * (1.0 + 2.0*q);
}

static inline postype mfm_dWdr_wendland2d(postype r, postype h)
{
	if(h <= 0) return 0;
	postype q = r / h;
	if(q >= 2.0) return 0;
	postype u = 0.5 * q;
	postype v = 1.0 - u;
	postype v3 = v*v*v;
	postype C = 7.0/(4.0*M_PI*h*h);
	return -10.0 * C * u * v3 / h;
}

/* 2D cubic spline (M4), Hopkins (2015) fiducial kernel.
 * W(q) = σ · f(q), σ = 10/(7π h²), support q ∈ [0,2].
 *   f(q) = 1 - 1.5 q² + 0.75 q³     for 0 ≤ q ≤ 1
 *        = 0.25 (2 - q)³            for 1 ≤ q ≤ 2
 * With h = η·sqrt(V), η ≈ 1.128 gives N_nb ≈ 4π η² ≈ 16.
 */
static inline postype mfm_W_cspline2d(postype r, postype h)
{
	if(h <= 0) return 0;
	postype q = r / h;
	if(q >= 2.0) return 0;
	postype sigma = 10.0/(7.0*M_PI*h*h);
	if(q < 1.0) return sigma*(1.0 - 1.5*q*q + 0.75*q*q*q);
	postype two_q = 2.0 - q;
	return sigma * 0.25 * two_q*two_q*two_q;
}

static inline postype mfm_dWdr_cspline2d(postype r, postype h)
{
	/* dW/dr = (σ/h) · df/dq
	 *   df/dq = -3q + 2.25 q²       (q ≤ 1)
	 *         = -0.75 (2-q)²        (1 ≤ q ≤ 2)
	 */
	if(h <= 0) return 0;
	postype q = r / h;
	if(q >= 2.0) return 0;
	postype sigma = 10.0/(7.0*M_PI*h*h);
	if(q < 1.0) return (sigma/h)*(-3.0*q + 2.25*q*q);
	postype two_q = 2.0 - q;
	return -(sigma/h) * 0.75 * two_q*two_q;
}

static inline int mfm_invert2x2(postype Exx, postype Exy, postype Eyx, postype Eyy,
		postype *Ixx, postype *Ixy, postype *Iyx, postype *Iyy)
{
	/* D-B5 fix: Invert a 2x2 matrix [[Exx,Exy],[Eyx,Eyy]] -> store into Ixx..Iyy.
	 * Returns 1 on success, 0 if near-singular.
	 * On failure, writes a ZERO matrix (not identity).  Callers then get
	 *   ∇Q = (E_inv) · S = 0,
	 * which degrades the particle to first-order (central state) — a safe
	 * and self-degrading fallback.  Identity would have given badly scaled
	 * gradients (~ O(1) instead of O(1/h²)) and corrupted the force loop.
	 * We also use a relative tolerance ‖E‖² · eps² to avoid triggering on
	 * legitimately small but non-singular E matrices in low-density regions.
	 */
	postype det = Exx*Eyy - Exy*Eyx;
	postype adet = det >= 0 ? det : -det;
	postype nrm2 = Exx*Exx + Exy*Exy + Eyx*Eyx + Eyy*Eyy;
	postype tol  = 1.0e-14 * nrm2 + 1.0e-30;
	if(adet < tol){
		*Ixx = 0.0; *Ixy = 0.0;
		*Iyx = 0.0; *Iyy = 0.0;
		return 0;
	}
	postype invdet = 1.0/det;
	*Ixx =  Eyy*invdet;
	*Ixy = -Exy*invdet;
	*Iyx = -Eyx*invdet;
	*Iyy =  Exx*invdet;
	return 1;
}

/* LagMFM tuning knobs (aligned with Hopkins 2015, MNRAS 450, 53).
 *
 *  LAGMFM_ETA         : h_i = eta * sqrt(V_i).  Cubic spline M4 kernel on
 *                       glass IC (Hopkins 2015 fiducial).  eta = 1.128 gives
 *                       N_nb ≈ 4π·eta² ≈ 16.
 *  LAGMFM_H_ITER      : max Newton iterations to converge h_i with
 *                       V_i = 1/n_i(h_i) self-consistent.  50 follows
 *                       Hopkins; bisection fallback triggers on oscillation.
 *  LAGMFM_H_TOL       : relative convergence tolerance on h_i.
 *  LAGMFM_PURE_GIZMO  : 1 = disable non-GIZMO extensions (Monaghan AV,
 *                       NS viscosity, CD10 shock switch) in av_mode=4;
 *                       0 = enable hybrid add-ons (LagMFM+NS).
 *  LAGMFM_WALL_NOSLIP : 0 = free-slip wall, 1 = no-slip wall.
 */
#define LAGMFM_ETA           ((postype)1.4)
#define LAGMFM_H_ITER        50
#define LAGMFM_H_TOL         ((postype)0.001)
#define LAGMFM_PURE_GIZMO    1
#define LAGMFM_WALL_NOSLIP   0

/* ================================================================
 *  updateDenW2Pressure2D_LagMFM (av_mode=4):
 *    Kernel-based density and matrix-weighted gradients (Hopkins 2015).
 *    Replaces Voronoi tessellation with a direct neighbor walk on the
 *    existing cell linked list.  Produces:
 *      - ibp->den, ibp->volume, ibp->csound, ibp->pressure
 *      - stress.gUxx..gUyy, divv, dPdx, dPdy
 *      - stress.E_inv_xx..E_inv_yy, stress.h_mfm
 *    NS stress tau is filled the same way as av_mode=1.
 * ================================================================ */
#ifdef USE_CUDA
/* w2 refresh helper — called from integrator AFTER GPU density kernel,
   which already computed w2ceil via nearest-neighbor in the neighbor loop.
   This handles w2 = f(P) from density results + applyW2Controls. */
static void lagmfm_w2_post_density(SimParameters *simpar, postype Dtime)
{
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	int i;
	for(i=0;i<nbp;i++){
		if(GAS_Kappa(simpar) < 0){
			bp[i].w2 = -GAS_Kappa(simpar);
		} else if(GAS_Kappa(simpar) > 0){
			bp[i].w2hydro = getw2forHydroParticle(simpar,(treevorork4particletype*)(bp+i),Dtime);
			applyW2Controls(simpar, (treevorork4particletype*)(bp+i), Dtime);
		} else {
			/* Kappa=0: w2ceil from GPU density kernel, clip w2 */
			bp[i].w2 = MIN(bp[i].w2, bp[i].w2ceil);
		}
	}
}
#endif
void updateDenW2Pressure2D_LagMFM(
		SimParameters *simpar,
		postype xmin, postype ymin, postype xmax, postype ymax,
		postype Gamma,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype)),
		postype Dtime
		){
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype nu_phys_val = GAS_VISCOSITY(simpar);
#if LAGMFM_PURE_GIZMO
	(void)nu_phys_val;   /* inviscid Euler → unused */
#endif

	/* Refresh w2 for Laguerre weight (reused for dpq + w2ceil tracking even
	 * though LagMFM uses h_mfm, not w2, as kernel bandwidth). */
	det2d_dpqRK4(simpar, paddingAllTreeParticles);
	int i;
	for(i=0;i<nbp;i++){
		if(GAS_Kappa(simpar) < 0){
			bp[i].w2 = -GAS_Kappa(simpar);
		} else if(GAS_Kappa(simpar) > 0){
			bp[i].w2hydro = getw2forHydroParticle(simpar,(treevorork4particletype*)(bp+i),Dtime);
			applyW2Controls(simpar, (treevorork4particletype*)(bp+i), Dtime);
		}
	}

	/* Build cell linked list */
	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	int mx, my;
	BASICCELL_MX(simpar) = mx = ceil((xmax-xmin)/cellsize);
	BASICCELL_MY(simpar) = my = ceil((ymax-ymin)/cellsize);
	CellType *cells = (VORO_BASICCELL(simpar) = (CellType*)my_malloc(sizeof(CellType)*mx*my));
	mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax, paddingAllTreeParticles);

	postype invcs = 1.0/cellsize;
	postype eta   = LAGMFM_ETA;

	/* -----------------------------------------------------------------
	 * Pass 1: kernel density + matrix-weighted gradients
	 * -----------------------------------------------------------------
	 *   n_i        = Σ_j  W(r_ij, h_i)
	 *   V_i        = 1 / n_i
	 *   ρ_i        = m_i · n_i
	 *   E_i^{αβ}   = Σ_j W_ij (x_j-x_i)^α (x_j-x_i)^β
	 *   ψ_j(x_i)   = W_ij · Σ_β E_inv^{αβ} (x_j-x_i)^β   (used in force)
	 *   ∇Q|_i^α    = Σ_β E_inv^{αβ} · Σ_j W_ij (Q_j-Q_i) (x_j-x_i)^β
	 *
	 * h_i is set from the previous volume:   h_i = eta * sqrt(V_i_prev).
	 * On first call V_i comes from kh_findVol (Voronoi) so the
	 * bootstrap is well behaved.
	 * ----------------------------------------------------------------- */
	int iy;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(iy=0; iy<my; iy++){
		int ix;
		for(ix=0; ix<mx; ix++){
			struct linkedlisttype *li = cells[ix + mx*iy].link;
			while(li){
				treevorostressrk4particletype *ibp =
						(treevorostressrk4particletype*)li;
				int iwall = (PINDX((treevorork4particletype*)ibp) == MAX_INDEX);
				if(iwall || IS_FLAG_ON(li,BoundaryGhostflag)){
					li = li->next;
					continue;
				}

				/* D-B1 fix: adaptive h_i via Newton iteration.
				 * Start with h_i = eta * sqrt(V_prev), then iterate:
				 *   1) compute n_i = Σ_j W(r_ij, h_i) and moments E, S
				 *   2) V_new = 1/n_i, h_new = eta * sqrt(V_new)
				 *   3) stop if |h_new - h_i| < tol * h_i (converged)
				 * Only the LAST iteration's E, S values are used downstream,
				 * so on non-convergence we accept the final iteration's state.
				 * nbr (cell walk radius) is recomputed each iteration since
				 * a grown h_i needs a wider stencil. */
				postype Vprev = ibp->volume > 0 ? ibp->volume : cellsize*cellsize;
				postype h_i = eta * sqrt(Vprev);

				postype n_i = 0;
				postype Exx=0, Exy=0, Eyy=0;
				postype Sxx_vx=0, Sxy_vx=0;
				postype Sxx_vy=0, Sxy_vy=0;
				postype Sxx_P =0, Sxy_P =0;
				postype Sxx_Rho=0, Sxy_Rho=0;
				/* Per-particle neighbor min/max for Hopkins (2015) B31 limiter. */
				postype P_min = ibp->pressure, P_max = ibp->pressure;
				postype vx_min = ibp->vx, vx_max = ibp->vx;
				postype vy_min = ibp->vy, vy_max = ibp->vy;
				postype rho_min = ibp->den, rho_max = ibp->den;

				/* Newton iteration with bisection fallback (D-B1 / Hopkins).
				 * Newton: h_new = eta*sqrt(1/n(h)).  If Newton oscillates,
				 * fall back to bisection on the residual R(h) = h - eta/√n(h).
				 * h_lo, h_hi bracket is maintained from the residual sign. */
				postype h_lo = 0, h_hi = 0;
				postype h_prev = h_i, dh_prev = 0;
				int h_iter_done = 0;
				int use_bisect = 0;
				int h_it;
				postype rho_ker = 0;
				for(h_it = 0; h_it < LAGMFM_H_ITER; h_it++){
					/* Reset accumulators each iteration. */
					n_i = 0;
					rho_ker = 0;
					Exx = Exy = Eyy = 0;
					Sxx_vx = Sxy_vx = 0;
					Sxx_vy = Sxy_vy = 0;
					Sxx_P  = Sxy_P  = 0;
					Sxx_Rho = Sxy_Rho = 0;
					P_min = P_max = ibp->pressure;
					vx_min = vx_max = ibp->vx;
					vy_min = vy_max = ibp->vy;
					rho_min = rho_max = ibp->den;

					postype two_h = 2.0 * h_i;
					postype two_h2 = two_h * two_h;
					int nbr = (int)ceil(two_h * invcs);
					if(nbr < 1) nbr = 1;
					if(nbr > 10) nbr = 10;

					int jy;
					for(jy = iy-nbr; jy <= iy+nbr; jy++){
						if(jy < 0 || jy >= my) continue;
						int jx;
						for(jx = ix-nbr; jx <= ix+nbr; jx++){
							if(jx < 0 || jx >= mx) continue;
							struct linkedlisttype *lj = cells[jx + mx*jy].link;
							while(lj){
								treevorostressrk4particletype *jbp =
										(treevorostressrk4particletype*)lj;
								postype dx = jbp->x - ibp->x;
								postype dy = jbp->y - ibp->y;
								postype r2 = dx*dx + dy*dy;
								if(r2 < two_h2){
									postype r = sqrt(r2);
									postype Wij = mfm_W_wendland2d(r, h_i);
									n_i += Wij;
									rho_ker += Wij * jbp->mass;
									/* E matrix is symmetric in 2D */
									Exx += Wij * dx * dx;
									Exy += Wij * dx * dy;
									Eyy += Wij * dy * dy;
									/* First moments of (Q_j - Q_i) */
									postype dvx = jbp->vx - ibp->vx;
									postype dvy = jbp->vy - ibp->vy;
									postype dP   = jbp->pressure - ibp->pressure;
									postype dRho = jbp->den      - ibp->den;
									Sxx_vx += Wij * dvx * dx;
									Sxy_vx += Wij * dvx * dy;
									Sxx_vy += Wij * dvy * dx;
									Sxy_vy += Wij * dvy * dy;
									Sxx_P  += Wij * dP  * dx;
									Sxy_P  += Wij * dP  * dy;
									Sxx_Rho+= Wij * dRho* dx;
									Sxy_Rho+= Wij * dRho* dy;
									/* Hopkins B31 neighbor extrema */
									if(jbp->pressure < P_min) P_min = jbp->pressure;
									if(jbp->pressure > P_max) P_max = jbp->pressure;
									if(jbp->vx < vx_min) vx_min = jbp->vx;
									if(jbp->vx > vx_max) vx_max = jbp->vx;
									if(jbp->vy < vy_min) vy_min = jbp->vy;
									if(jbp->vy > vy_max) vy_max = jbp->vy;
									if(jbp->den < rho_min) rho_min = jbp->den;
									if(jbp->den > rho_max) rho_max = jbp->den;
								}
								lj = lj->next;
							}
						}
					}

					if(n_i <= 0) break;  /* isolated */

					postype V_new = 1.0 / n_i;
					postype h_target = eta * sqrt(V_new);
					postype R = h_i - h_target;   /* residual */
					/* Maintain bisection bracket from residual sign. */
					if(R > 0){ h_hi = h_i; }
					else     { h_lo = h_i; }

					postype h_new;
					if(use_bisect && h_lo > 0 && h_hi > 0){
						h_new = 0.5*(h_lo + h_hi);
					} else {
						h_new = h_target;
						/* Detect Newton oscillation: step reversal of similar
						 * magnitude → switch to bisection for the rest. */
						postype dh = h_new - h_i;
						if(h_it > 0 && dh*dh_prev < 0 &&
						   fabs(dh) > 0.5*fabs(dh_prev) &&
						   h_lo > 0 && h_hi > 0){
							use_bisect = 1;
							h_new = 0.5*(h_lo + h_hi);
						}
						dh_prev = dh;
					}
					postype adh = fabs(h_new - h_i);
					h_prev = h_i;
					h_i = h_new;
					if(adh < LAGMFM_H_TOL * h_i){
						h_iter_done = 1;
						break;
					}
				}
				(void)h_prev;
				(void)h_iter_done;  /* reserved for optional diagnostics */

				/* Finalize density / volume */
				if(n_i <= 0){
					/* Isolated particle — retain previous state */
					li = li->next;
					continue;
				}
				postype Vi = 1.0 / n_i;
				ibp->volume = Vi;
				/* Mass-weighted density (correct for unequal-mass IC).
				 * ρ_i = Σ_j m_j · W_ij; reduces to m·n_i when all m_j equal. */
				ibp->den    = rho_ker;

				/* Invert E to get the matrix-weighted gradient operator */
				postype Einv_xx, Einv_xy, Einv_yx, Einv_yy;
				mfm_invert2x2(Exx, Exy, Exy, Eyy,
						&Einv_xx, &Einv_xy, &Einv_yx, &Einv_yy);

				ibp->stress.E_inv_xx = Einv_xx;
				ibp->stress.E_inv_xy = Einv_xy;
				ibp->stress.E_inv_yx = Einv_yx;
				ibp->stress.E_inv_yy = Einv_yy;
				ibp->stress.h_mfm    = h_i;

				/* Gradients:  ∇Q|_i^α = Σ_β (E_inv)^{αβ} Σ_j W_ij dQ_ij dx_ij^β
				 * (no 1/n_i factor — it cancels between E and S because we
				 *  dropped the common 1/n_i prefactor from both.) */
				postype gUxx = Einv_xx*Sxx_vx + Einv_xy*Sxy_vx;
				postype gUxy = Einv_yx*Sxx_vx + Einv_yy*Sxy_vx;
				postype gUyx = Einv_xx*Sxx_vy + Einv_xy*Sxy_vy;
				postype gUyy = Einv_yx*Sxx_vy + Einv_yy*Sxy_vy;
				postype dPdx = Einv_xx*Sxx_P  + Einv_xy*Sxy_P;
				postype dPdy = Einv_yx*Sxx_P  + Einv_yy*Sxy_P;
				postype dRhodx = Einv_xx*Sxx_Rho + Einv_xy*Sxy_Rho;
				postype dRhody = Einv_yx*Sxx_Rho + Einv_yy*Sxy_Rho;

				/* Hopkins (2015) B31 gradient-scaling limiter with ADAPTIVE β_i.
				 *
				 *   β_i = max(β_min, β_max · min(1, N_crit/N_cond))
				 *   α_Q = min(1, β_i·(Q_max-Q_i)/(|∇Q|·h_i), β_i·(Q_i-Q_min)/(|∇Q|·h_i))
				 *
				 * N_cond = λ_max/λ_min of E (2×2 symmetric PD): large when
				 * neighborhood is degenerate (e.g. rolled-up vortex edges).
				 * In that regime β drops toward β_min=1 → tight limiter
				 * → suppresses grid-noise/sub-mode amplification.
				 * Matches Hopkins Appendix B (β_min=1, β_max=2, N_crit=10).
				 */
				postype Ncond_i;
				{
					postype tr  = Exx + Eyy;
					postype det = Exx*Eyy - Exy*Exy;
					postype disc = (Exx-Eyy)*(Exx-Eyy) + 4.0*Exy*Exy;
					postype sqrtdisc = sqrt(disc > 0 ? disc : 0);
					postype lam_max = 0.5*(tr + sqrtdisc);
					postype lam_min = 0.5*(tr - sqrtdisc);
					if(det <= 0 || lam_min <= 0)  Ncond_i = 1.0e30;
					else                          Ncond_i = lam_max / lam_min;
				}
				{
					postype recon_scale = h_i;
					postype N_crit = (postype)10.0;
					postype beta_lim = fmax((postype)1.0,
					                        (postype)2.0 * fmin((postype)1.0, N_crit / Ncond_i));
					/* Pressure */
					postype gmag_P = sqrt(dPdx*dPdx + dPdy*dPdy) * recon_scale;
					if(gmag_P > 0){
						postype a_up = beta_lim * (P_max - ibp->pressure) / gmag_P;
						postype a_dn = beta_lim * (ibp->pressure - P_min) / gmag_P;
						postype alpha = fmin(1.0, fmin(a_up, a_dn));
						if(alpha < 0) alpha = 0;
						dPdx *= alpha; dPdy *= alpha;
					}
					/* vx */
					postype gmag_vx = sqrt(gUxx*gUxx + gUxy*gUxy) * recon_scale;
					if(gmag_vx > 0){
						postype a_up = beta_lim * (vx_max - ibp->vx) / gmag_vx;
						postype a_dn = beta_lim * (ibp->vx - vx_min) / gmag_vx;
						postype alpha = fmin(1.0, fmin(a_up, a_dn));
						if(alpha < 0) alpha = 0;
						gUxx *= alpha; gUxy *= alpha;
					}
					/* vy */
					postype gmag_vy = sqrt(gUyx*gUyx + gUyy*gUyy) * recon_scale;
					if(gmag_vy > 0){
						postype a_up = beta_lim * (vy_max - ibp->vy) / gmag_vy;
						postype a_dn = beta_lim * (ibp->vy - vy_min) / gmag_vy;
						postype alpha = fmin(1.0, fmin(a_up, a_dn));
						if(alpha < 0) alpha = 0;
						gUyx *= alpha; gUyy *= alpha;
					}
					/* ρ */
					postype gmag_rho = sqrt(dRhodx*dRhodx + dRhody*dRhody) * recon_scale;
					if(gmag_rho > 0){
						postype a_up = beta_lim * (rho_max - ibp->den) / gmag_rho;
						postype a_dn = beta_lim * (ibp->den - rho_min) / gmag_rho;
						postype alpha = fmin(1.0, fmin(a_up, a_dn));
						if(alpha < 0) alpha = 0;
						dRhodx *= alpha; dRhody *= alpha;
					}
				}

				ibp->stress.gUxx = gUxx;
				ibp->stress.gUxy = gUxy;
				ibp->stress.gUyx = gUyx;
				ibp->stress.gUyy = gUyy;
				ibp->stress.divv = gUxx + gUyy;
				ibp->stress.dPdx = dPdx;
				ibp->stress.dPdy = dPdy;
				ibp->stress.dRhodx = dRhodx;
				ibp->stress.dRhody = dRhody;

				li = li->next;
			}
		}
	}

	/* -----------------------------------------------------------------
	 * Pass 2: pressure, sound speed, NS stress tensor (τ = -ν ρ S_dev)
	 *
	 * A-M1 analog: deviatoric NS stress with (2/d)·divv trace subtraction.
	 *   We use d = 3 (3D slab / quasi-3D convention).  For truly 2D NS
	 *   the coefficient would be (2/2)·divv.  Impact on KH (divv ≈ 0) is
	 *   negligible, but matters at the ~ν·divv level for compressible
	 *   RT/Sod-2D.  Convention matches av_mode=1 (see updateDenW2Pressure2DBlend).
	 * Sign: τ_code = -ν ρ S_dev (negative of physical τ_NS).  The force
	 *   loop computes τ_NS·A via tau_A = -(τ_code·A).
	 *
	 * A-M2 analog: stride-aware access via TVORORK4_DDINFO.  bp is typed
	 *   treevorostressrk4particletype (av_mode >= 1 allocates this), so a
	 *   plain bp[i] works, but we honor n_size for future-proofing.
	 * ----------------------------------------------------------------- */
	{
		size_t p_size2 = TVORORK4_DDINFO(simpar)[0].n_size;
		char *bp_raw2  = (char*)VORORK4_TBP(simpar);
		for(i=0;i<nbp;i++){
			treevorostressrk4particletype *bpi =
				(treevorostressrk4particletype*)(bp_raw2 + i*p_size2);
			bpi->pressure = bpi->ie/bpi->volume*(Gamma-1);
			if(bpi->pressure <= 0){
				bpi->pressure = 1e-6;
				bpi->ie = bpi->pressure * bpi->volume / (Gamma-1);
			}
			bpi->csound = sqrt(Gamma*bpi->pressure/bpi->den);

#if LAGMFM_PURE_GIZMO
			/* Pure Hopkins (2015): inviscid Euler — τ = 0. */
			bpi->stress.tauxx = 0;
			bpi->stress.tauxy = 0;
			bpi->stress.tauyy = 0;
#else
			/* NS-stress: physical viscosity only. CD10 NS-stress path removed
			 * (caused Nx² K-runaway via h·c_s); CD10 acts as viscous pressure. */
			postype nu = (nu_phys_val > 0) ? nu_phys_val : 0;
			postype divv = bpi->stress.divv;
			bpi->stress.tauxx = -nu * bpi->den * (2.0*bpi->stress.gUxx - (2.0/3.0)*divv);
			bpi->stress.tauxy = -nu * bpi->den * (bpi->stress.gUxy + bpi->stress.gUyx);
			bpi->stress.tauyy = -nu * bpi->den * (2.0*bpi->stress.gUyy - (2.0/3.0)*divv);
#endif
		}
	}

	my_free(VORO_BASICCELL(simpar));
	my_free(VORORK4_TBPP(simpar));
}

/* ================================================================
 *  hllc_face_2d: TRUE HLLC approximate Riemann solver
 *    Ports GIZMO reimann.h:527-593 (get_wavespeeds_and_pressure_star).
 *    Returns star-region pressure P_M and normal velocity S_M (contact).
 *
 *    Three-stage fallback chain:
 *      1) Primary: Gaburov/Davis wave speeds + HLLC star state
 *      2) Fallback: Roe-averaged wave speeds (better accuracy near shocks)
 *      3) Last resort: Primitive-variable Rusanov-like bounds
 *
 *    Previous impl was TSRS (Toro 1999, Eq.10.72) — less dissipative at
 *    contacts and produces faster-than-Hopkins KH growth.  Proper HLLC
 *    uses S_L/S_R wave-speed upwinding which adds correct contact
 *    dissipation matching GIZMO behavior.
 * ================================================================ */
/* Phase-1 Sedov probe (env SEDOV_PHASE1=1). Fixed particle mass.
 * Extreme faces, including an ambient-pressure floor, take P* and v*
 * from the HLL average state. Dissipative dK heating is off, and the
 * kick stores that face work in the total energy, then sets
 * ie = E − kinetic. Gated so other tests keep the existing path. */
int cyl_wall_query(postype x, postype y, postype *nx, postype *ny);

static int sedov_phase1_on(void){
	static int cached = -1;
	if(cached < 0){
		const char *e = getenv("SEDOV_PHASE1");
		cached = (e && e[0] == '1') ? 1 : 0;
	}
	return cached;
}

static inline void hll_star_state(
		postype rhoL, postype pL, postype vnL, postype cL,
		postype rhoR, postype pR, postype vnR, postype cR,
		postype Gamma,
		postype *pstar, postype *vnstar)
{
	postype SL = fmin(vnL - cL, vnR - cR);
	postype SR = fmax(vnL + cL, vnR + cR);
	/* No upwind selection here. This is the HLL average state between the
	 * two waves, used as the face pressure and velocity of a moving
	 * (Lagrangian) face, not an Eulerian flux at x/t = 0. The old
	 * "SL >= 0 -> left state, SR <= 0 -> right state" test is made in
	 * the frame of the caller, which is the lab frame for the extreme
	 * face: in an orbiting disk (|v| >> c) it returned the hot cell's own
	 * P and v_n, so a cold neighbour expanded against the hot pressure and
	 * went to ie < 0 (Kepler floor runaway, see code_review_grokbot.md).
	 * The average state is Galilean covariant (P* invariant, v* shifts
	 * with the frame), so dropping the test gives the frame-independent
	 * answer, and it is identical wherever SL < 0 < SR already held. */
	postype gm1 = Gamma - (postype)1;
	if(gm1 < (postype)1e-8) gm1 = (postype)1e-8;
	postype rhoLs = fmax(rhoL, (postype)1e-30);
	postype rhoRs = fmax(rhoR, (postype)1e-30);
	/* EL, ER are specific. The HLL average is on the conserved densities. */
	postype EL = pL/(gm1*rhoLs) + (postype)0.5*vnL*vnL;
	postype ER = pR/(gm1*rhoRs) + (postype)0.5*vnR*vnR;
	postype EdenL = rhoL * EL, EdenR = rhoR * ER;
	postype denom = SR - SL;
	if(fabs(denom) < (postype)1e-30){
		*pstar = (postype)0.5*(pL+pR);
		*vnstar = (postype)0.5*(vnL+vnR);
		return;
	}
	postype FrL = rhoL*vnL, FrR = rhoR*vnR;
	postype FmL = rhoL*vnL*vnL + pL, FmR = rhoR*vnR*vnR + pR;
	postype FeL = vnL*(EdenL + pL), FeR = vnR*(EdenR + pR);
	postype rhoS = (SR*rhoR - SL*rhoL - (FrR - FrL)) / denom;
	postype momS = (SR*(rhoR*vnR) - SL*(rhoL*vnL) - (FmR - FmL)) / denom;
	postype ES   = (SR*EdenR - SL*EdenL - (FeR - FeL)) / denom;
	if(!(rhoS > (postype)1e-30) || isnan(rhoS) || isinf(rhoS)
			|| isnan(momS) || isinf(momS) || isnan(ES) || isinf(ES)){
		*pstar = (postype)0.5*(pL+pR);
		*vnstar = (postype)0.5*(vnL+vnR);
		return;
	}
	postype vnS = momS / rhoS;
	postype eint = ES/rhoS - (postype)0.5*vnS*vnS;
	postype PS = gm1 * rhoS * eint;
	if(!(PS > 0) || isnan(PS) || isinf(PS) || isnan(vnS) || isinf(vnS)){
		*pstar = (postype)0.5*(pL+pR);
		*vnstar = (postype)0.5*(vnL+vnR);
		return;
	}
	*pstar = PS;
	*vnstar = vnS;
}

static int phase1_ie_clips = 0;
/* KDK clip bookkeeping, summed over the kicks of one step on this rank.
 * clip_dke is the kinetic energy removed by the velocity rescale.
 * clip_inj is the energy added when E < 0 is raised to 0.
 * clip_dL is the change of angular momentum about the Kepler centre. */
static double phase1_clip_dke = 0, phase1_clip_inj = 0, phase1_clip_dL = 0;
static long phase1_clip_events = 0;
/* Central mass GM=1. Active only for EUNHA_IC=kepler.
 * Default is the GIZMO point-mass acceleration -r_hat/R^2.
 * EUNHA_KEPLER_EPS>0 switches on the softened force, which must
 * match the circular speed set in the Kepler initial condition. */
static void kepler_accel(postype x, postype y, postype *ax, postype *ay){
	/* Kepler parameters are process-constant in a run. This function is
	 * called serially for every native RK stage particle, so resolve the
	 * environment once per MPI process instead of parsing it per site. */
	static int configured = 0, active = 0;
	static postype cx, cy, eps;
	if(!configured){
		const char *e = getenv("EUNHA_IC");
		active = e && strcmp(e, "kepler") == 0;
		if(active){
			const char *cxe = getenv("EUNHA_KEPLER_CX");
			const char *cye = getenv("EUNHA_KEPLER_CY");
			const char *ee = getenv("EUNHA_KEPLER_EPS");
			cx = cxe && cxe[0] ? atof(cxe) : (postype)2.0;
			cy = cye && cye[0] ? atof(cye) : (postype)2.0;
			eps = ee && ee[0] ? atof(ee) : (postype)0.0;
		}
		configured = 1;
	}
	if(!active) return;
	postype dx = x - cx, dy = y - cy;
	postype r2 = dx*dx + dy*dy;
	postype f;
	if(eps > 0){
		postype R2 = r2 + eps*eps;
		f = -1.0 / (R2 * sqrt(R2));
	}else if(r2 > (postype)1e-16){
		postype invr = 1.0 / sqrt(r2);
		f = -invr * invr * invr;
	}else{
		return;
	}
	*ax += dx * f;
	*ay += dy * f;
}


/* GFS_E_AUDIT=1: split the RK4 energy change of one step into
 *   hyd  = sum_k w_k sum_i die_i dt   (face fluxes; 0 if every face pair
 *          uses one pressure and one face velocity on both ends)
 *   wg   = sum_k w_k sum_i m v_i.g_i dt (gravity work seen by RK4)
 * and compare with the actual change of E_hyd and E_pot at the end of the
 * step: rk_hyd = dE_hyd - hyd - wg - floors, rk_pot = dE_pot + wg. These two
 * are the RK4 time-discretisation residuals (KE is quadratic in v; the
 * stage rates cancel pairwise but the final kinetic energy is not their
 * weighted sum). Diagnostic only. */
static int gfs_eaud_on(void){
	static int on = -1;
	if(on < 0){ const char *s = getenv("GFS_E_AUDIT"); on = (s && atoi(s) > 0) ? 1 : 0; }
	return on;
}
static double gfs_eaud_hyd = 0, gfs_eaud_wg = 0, gfs_eaud_eh0 = 0, gfs_eaud_ep0 = 0;
static double gfs_eaud_hyd_abs = 0;
static postype kepler_phi(postype x, postype y);
static void gfs_eaud_stage(treevorostressrk4particletype *sbp, int np,
		int (*targetBP)(treevorork4particletype*, postype, postype),
		postype Lx, postype Ly, postype dt, double w);
static void gfs_eaud_start(treevorostressrk4particletype *sbp, int np,
		int (*targetBP)(treevorork4particletype*, postype, postype),
		postype Lx, postype Ly);

/* GFS mode (av_mode 5) and Laguerre weights from GAS kappa do not mix.
 * kappa > 0: hydro-derived weights move the faces and the HLL face flux is
 * applied on top, so the same physics is counted twice. kappa < 0: a
 * uniform nonzero w2 silently turns off the face-rotation term. Force
 * kappa = 0 (w2 = 0 exactly) unless GFS_ALLOW_KAPPA=1 (default 0, for
 * future experiments). Called after the parameters are read (eunha2.c) and
 * at the first RK4 blend step. Returns 1 when kappa was reset. */
int gfs_kappa_guard(SimParameters *simpar, const char *where){
	const char *e = getenv("GFS_ALLOW_KAPPA");
	int allow = (e && atoi(e) > 0);
	if(GAS_AVMODE(simpar) != 5 || GAS_Kappa(simpar) == 0) return 0;
	if(allow){
		if(MYID(simpar) == 0)
			fprintf(stderr, "[KAPPA_GUARD] %s: av_mode=5 with GAS kappa=%g kept (GFS_ALLOW_KAPPA=1). Experimental.\n",
				where, (double)GAS_Kappa(simpar));
		return 0;
	}
	if(MYID(simpar) == 0)
		fprintf(stderr, "[KAPPA_GUARD] WARNING %s: av_mode=5 (GFS) with GAS kappa=%g. %s Forcing kappa=0 (w2=0). Set GFS_ALLOW_KAPPA=1 to keep it.\n",
			where, (double)GAS_Kappa(simpar),
			GAS_Kappa(simpar) > 0 ? "Hydro Laguerre weights plus the HLL face flux count the same physics twice."
			                      : "A uniform w2 disables the face-rotation term.");
	GAS_Kappa(simpar) = 0;
	return 1;
}

static void kepler_center(postype *cx, postype *cy){
	const char *cxe = getenv("EUNHA_KEPLER_CX");
	const char *cye = getenv("EUNHA_KEPLER_CY");
	*cx = cxe && cxe[0] ? atof(cxe) : (postype)2.0;
	*cy = cye && cye[0] ? atof(cye) : (postype)2.0;
}

/* Potential of the same central mass, for the energy diagnostics only.
 * Plummer when EUNHA_KEPLER_EPS>0, which is the potential of the
 * softened force above. Returns 0 when EUNHA_IC is not kepler. */
static postype kepler_phi(postype x, postype y){
    postype cx,cy,eps;
    if(gfs_native_const_config_on()){
        static int state=0,active=0;
        static postype cached_cx,cached_cy,cached_eps;
        if(__atomic_load_n(&state,__ATOMIC_ACQUIRE)!=2){
            int expected=0;
            if(__atomic_compare_exchange_n(&state,&expected,1,0,__ATOMIC_ACQ_REL,__ATOMIC_ACQUIRE)){
                const char *e=getenv("EUNHA_IC");active=e && strcmp(e,"kepler")==0;
                if(active){
                    const char *cxe=getenv("EUNHA_KEPLER_CX"),*cye=getenv("EUNHA_KEPLER_CY"),*ee=getenv("EUNHA_KEPLER_EPS");
                    cached_cx=cxe && cxe[0]?atof(cxe):(postype)2.0;
                    cached_cy=cye && cye[0]?atof(cye):(postype)2.0;
                    cached_eps=ee && ee[0]?atof(ee):(postype)0.0;
                }
                __atomic_store_n(&state,2,__ATOMIC_RELEASE);
            }else{while(__atomic_load_n(&state,__ATOMIC_ACQUIRE)!=2){}}
        }
        if(!active)return 0;
        cx=cached_cx;cy=cached_cy;eps=cached_eps;
    }else{
        const char *e=getenv("EUNHA_IC");
        if(!e || strcmp(e,"kepler")!=0)return 0;
        const char *cxe=getenv("EUNHA_KEPLER_CX"),*cye=getenv("EUNHA_KEPLER_CY"),*ee=getenv("EUNHA_KEPLER_EPS");
        cx=cxe && cxe[0]?atof(cxe):(postype)2.0;
        cy=cye && cye[0]?atof(cye):(postype)2.0;
        eps=ee && ee[0]?atof(ee):(postype)0.0;
    }
	postype dx = x - cx, dy = y - cy;
	postype r2 = dx*dx + dy*dy + eps*eps;
	if(!(r2 > (postype)1e-32)) return 0;
	return -(postype)1.0 / sqrt(r2);
}

static void gfs_eaud_stage(treevorostressrk4particletype *sbp, int np,
		int (*targetBP)(treevorork4particletype*, postype, postype),
		postype Lx, postype Ly, postype dt, double w){
	int i;
	double h = 0, ha = 0, g = 0;
	for(i=0;i<np;i++){
		if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
		postype gx = 0, gy = 0;
		kepler_accel(sbp[i].x, sbp[i].y, &gx, &gy);
		double Edot = gfs_t64_Edot(sbp+i);
		h  += Edot * (double)dt;
		ha += fabs(Edot * (double)dt);
		g  += (double)sbp[i].mass * ((double)sbp[i].vx*gx + (double)sbp[i].vy*gy) * (double)dt;
	}
	gfs_eaud_hyd += w*h; gfs_eaud_hyd_abs += w*ha; gfs_eaud_wg += w*g;
}
static void gfs_eaud_start(treevorostressrk4particletype *sbp, int np,
		int (*targetBP)(treevorork4particletype*, postype, postype),
		postype Lx, postype Ly){
	int i;
	double eh = 0, ep = 0;
	for(i=0;i<np;i++){
		if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
		double m = (double)sbp[i].mass;
		eh += gfs_t64_U(sbp+i) + 0.5*m*((double)sbp[i].vx*sbp[i].vx + (double)sbp[i].vy*sbp[i].vy);
		ep += m*(double)kepler_phi(sbp[i].x, sbp[i].y);
	}
	gfs_eaud_eh0 = eh; gfs_eaud_ep0 = ep;
	gfs_eaud_hyd = gfs_eaud_wg = gfs_eaud_hyd_abs = 0;
}

/* Orbital time step for the central mass. EUNHA_KEPLER_DTETA = eta > 0
 * limits dt to eta * (R^2+eps^2)^(3/4), i.e. eta/(2 pi) of the local
 * orbital period. Default 0 leaves dt alone. Returns a global minimum. */
static postype kepler_dt_limit(SimParameters *simpar, void *base, size_t stride, int np){
	static int cached = 0;
	static postype eta = 0;
	if(!cached){
		const char *s = getenv("EUNHA_KEPLER_DTETA");
		eta = (s && s[0]) ? atof(s) : (postype)0;
		cached = 1;
	}
	const char *e = getenv("EUNHA_IC");
	postype dtl = (postype)1e30, dtg;
	if(eta > 0 && e && strcmp(e, "kepler") == 0){
		const char *cxe = getenv("EUNHA_KEPLER_CX");
		const char *cye = getenv("EUNHA_KEPLER_CY");
		const char *ee = getenv("EUNHA_KEPLER_EPS");
		postype cx = cxe && cxe[0] ? atof(cxe) : (postype)2.0;
		postype cy = cye && cye[0] ? atof(cye) : (postype)2.0;
		postype eps = ee && ee[0] ? atof(ee) : (postype)0.0;
		int i;
		for(i=0;i<np;i++){
			treevorork4particletype *b = (treevorork4particletype*)((char*)base + (size_t)i*stride);
			postype dx = b->x - cx, dy = b->y - cy;
			postype r2 = dx*dx + dy*dy + eps*eps;
			postype d = eta * pow((double)r2, 0.75);
			if(d < dtl) dtl = d;
		}
	}
	MPI_Allreduce(&dtl, &dtg, 1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
	return dtg;
}

/* Voronoi bisector normal speed at the face centroid.
 * w = 0: u_n = n·ū − (u_q−u_p)·(c_f−m)/d. The second term is
 * zero when the centroid sits on the midpoint.
 * (cx, cy) is the face centroid relative to particle i (corner coordinates
 * are local to the generator, see Voro2D_FindVC), so m = (x_j - x_i)/2.
 * Laguerre faces (either w2 nonzero): only with laguerre = 1
 * (GFS_LAGUERRE_ROTATION). The reference point is then the anchor
 * a - x_i = fact1 (x_j - x_i), fact1 = (1 + (w2i - w2j)/d^2)/2, the point
 * whose velocity get2dUpqradRk4 returns. The w = 0 branch is unchanged. */
static void voronoi_face_rotation(Voro2D_point *urad,
		postype cx, postype cy,
		postype xi, postype yi, postype xj, postype yj,
		postype vxi, postype vyi, postype vxj, postype vyj,
		postype erx, postype ery, postype dist,
		postype w2i, postype w2j, int laguerre)
{
	postype dx, dy, delta;
	if(!(dist > (postype)0)) return;
	if(w2i == (postype)0 && w2j == (postype)0){
		dx = cx - (postype)0.5 * (xj - xi);
		dy = cy - (postype)0.5 * (yj - yi);
	} else {
		postype rx = xj - xi, ry = yj - yi;
		postype fact1;
		if(!laguerre) return;
		/* Same d^2 and fact1 as get2dUpqradRk4. */
		fact1 = (postype)0.5 * ((postype)1 + (w2i - w2j) / (rx*rx + ry*ry));
		dx = cx - fact1 * rx;
		dy = cy - fact1 * ry;
	}
	delta = -((vxj - vxi) * dx + (vyj - vyi) * dy) / dist;
	urad->x += delta * erx;
	urad->y += delta * ery;
}

/* get2dUpqradRk4 plus, under GFS_W2_LINEAR, the exact weight term
 * (Wdot_p - Wdot_q)/(2d) along e (Wdot in w2hydro). */
static inline Voro2D_point gfs_upqrad_rk4(treevorork4particletype *p,
		treevorork4particletype *q, postype dtold){
	Voro2D_point u = get2dUpqradRk4(p, q, dtold);
	if(gfs_dynw2_active){
		/* Wall mirror (MAX_INDEX): use the cell's own rate. */
		double wp = dyn_wdot(p);
		double wq = (PINDX(q) == MAX_INDEX) ? wp : dyn_wdot(q);
		postype ex = q->x - p->x, ey = q->y - p->y;
		postype d2 = ex*ex + ey*ey;
		if(d2 > 0){
			postype f = (postype)((wp - wq) / (2*d2));
			u.x += f*ex; u.y += f*ey;
		}
	} else if(gfs_w2lin_active){
		postype ex = q->x - p->x, ey = q->y - p->y;
		postype d2 = ex*ex + ey*ey;
		if(d2 > 0){
			postype f = (p->w2hydro - q->w2hydro) / (2*d2);
			u.x += f*ex; u.y += f*ey;
		}
	}
	return u;
}

/* SEDOV_PHASE1 stores dE/dt in die. RK4 must not add that to ie. */
static postype phase1_ie_stage(treevorostressrk4particletype *p, postype dt)
{
	return p->weight_thermal.Udot*dt; /* Direct native double -P dV, no float die. */
	postype dke;
	if(gfs_thermal64_requested() && GFS_T64_TAGGED(*p))
		return (postype)(GFS_T64_RHS(*p) * (double)dt);
	if(!sedov_phase1_on()) return p->die * dt;
	dke = p->mass * (p->vx * p->ax + p->vy * p->ay);
	return (p->die - dke) * dt;
}

static inline void phase1_half_kick(treevorostressrk4particletype *p,
		postype half_dt, postype ax_ext, postype ay_ext){
	postype m = p->mass;
	/* Hydro acceleration only. External gravity is applied after the
	 * energy fix so a potential, which is not in E, cannot zero ie. */
	postype ax = p->ax, ay = p->ay;
	postype vx0 = p->vx, vy0 = p->vy;
	postype ke0 = (postype)0.5 * m * (vx0*vx0 + vy0*vy0);
	postype E = p->ie + ke0 + p->die * half_dt;
	p->vx = vx0 + ax * half_dt;
	p->vy = vy0 + ay * half_dt;
	postype ke1 = (postype)0.5 * m * (p->vx*p->vx + p->vy*p->vy);
	postype ie1 = E - ke1;
	if(ie1 > (postype)0){
		p->ie = ie1;
	} else {
		/* (1/2) m |a Δt|^2 is not carried by the face flux. Subtracting
		 * the whole new kinetic energy therefore wipes the PdV heat and
		 * the cold shock never builds pressure. Keep the first-order
		 * internal energy and shed only the surplus kinetic energy. */
		postype work = m * (vx0*ax + vy0*ay) * half_dt;
		postype ie_pdv = p->ie + p->die * half_dt - work;
		if(ie_pdv < (postype)0) ie_pdv = (postype)0;
		postype ie_keep = (E > ie_pdv) ? ie_pdv : ((E > (postype)0) ? E : (postype)0);
		postype ke_allow = E - ie_keep;
		if(ke_allow < (postype)0) ke_allow = (postype)0;
		if(ie_keep <= (postype)0) phase1_ie_clips++;
		phase1_clip_events++;
		{
			postype vxb = p->vx, vyb = p->vy;
			if(ke1 > (postype)0 && ke_allow < ke1){
				postype sc = sqrt(ke_allow / ke1);
				phase1_clip_dke += (double)(ke1 - ke_allow);
				postype kcx, kcy;
				kepler_center(&kcx, &kcy);
				phase1_clip_dL += (double)(m * (sc - (postype)1)
						* ((p->x - kcx)*vyb - (p->y - kcy)*vxb));
			}
			if(E < (postype)0) phase1_clip_inj += (double)(-E);
		}
		if(ke1 > (postype)0 && ke_allow < ke1){
			postype s = sqrt(ke_allow / ke1);
			p->vx *= s;
			p->vy *= s;
		} else if(!(ke_allow > (postype)0)){
			p->vx = 0;
			p->vy = 0;
		}
		p->ie = ie_keep;
	}
	p->vx += ax_ext * half_dt;
	p->vy += ay_ext * half_dt;
}

/* Fix C v2 (2026-05-12): face-level near-vacuum guard with floor discriminator.
 *   v1 (engage on any ratio>100) also caught shock-front faces where pmin is at
 *   the ambient pressure floor (P_amb~1e-5). At a real shock front, pmin sits
 *   near the floor while pmax is post-shock — ratio is millions but the face
 *   is physical, and HLLC must drive shock propagation. Engaging Fix C there
 *   collapsed pstar to floor and killed outward force → shock front instability.
 *
 *   v2 adds pmin > HLLC_VACUUM_PMIN_GUARD: only engage when BOTH sides are
 *   well above floor (i.e., interior post-shock cells, one rarefaction-cooled).
 *   The Sedov Mode 2 pathological case had pmin=0.74 — well above 0.01. */
#ifndef HLLC_VACUUM_PRATIO
#define HLLC_VACUUM_PRATIO 100.0
#endif
#ifndef HLLC_VACUUM_PMIN_GUARD
#define HLLC_VACUUM_PMIN_GUARD 0.01
#endif

/* Acceleration CFL (Mode 2 mitigation):
 * Constrain dt < ACC_CFL_FRAC · sqrt(h_i / |a_i|), so cell displacement
 * under current acceleration stays a small fraction of cell size.  Catches
 * Sedov shock-front overshoot where ∇P/ρ jumps 4+ orders in one step
 * (acceleration explosion that K-based CFL alone cannot anticipate). */
#ifndef ACC_CFL_FRAC
#define ACC_CFL_FRAC ((postype)0.25)
#endif

/* dK-aware CFL (Mode 2 mitigation):
 * Shock-front cells can develop |dK| ~ 1e+9 spikes in Sedov 2D, which
 * overshoot the cell's K in a single substep. Rather than clipping dK
 * (breaks energy/entropy conservation), constrain dt so that the relative
 * change |dK|·dt / K stays below DKCFL_FRAC.  DKCFL_KFLOOR prevents
 * degeneracy for cold cells (K≈0) where dt would otherwise → 0. */
#ifndef DKCFL_FRAC
#define DKCFL_FRAC ((postype)0.1)
#endif
#ifndef DKCFL_KFLOOR
#define DKCFL_KFLOOR ((postype)1.0e-10)
#endif

static inline void hllc_face_2d(
		postype rhoL, postype pL, postype vnL, postype cL,
		postype rhoR, postype pR, postype vnR, postype cR,
		postype Gamma,
		postype *pstar, postype *vnstar)
{
	const postype tiny = (postype)1.0e-30;
	postype S_L, S_R, S_M, P_M;
	postype cmax = cL > cR ? cL : cR;

	/* Phase 1: HLL average only when the two pressures differ by the extreme
	 * ratio. A uniformly cold face, as in the Noh inflow, stays on HLLC. */
	if(sedov_phase1_on()){
		postype pmin = pL < pR ? pL : pR;
		postype pmax = pL > pR ? pL : pR;
		if(pmax > (postype)100.0 * fmax(pmin, (postype)1.0e-30)){
			hll_star_state(rhoL, pL, vnL, cL, rhoR, pR, vnR, cR, Gamma, pstar, vnstar);
			return;
		}
	}

	/* Fix C v2: extreme P-ratio guard (HLLE fallback), only for interior cells */
	{
		postype pmin = pL < pR ? pL : pR;
		postype pmax = pL > pR ? pL : pR;
		if(pmin > HLLC_VACUUM_PMIN_GUARD && pmax > HLLC_VACUUM_PRATIO * pmin){
			*pstar  = pmin;
			*vnstar = 0.5*(vnL + vnR);
			return;
		}
	}

	/* Vacuum check: large rarefaction → no valid Riemann solution */
	if((vnR - vnL) > cmax){
		*pstar = tiny; *vnstar = 0.5*(vnL + vnR);
		return;
	}

	/* --- Primary: Gaburov 'simplest' HLLC (Davis wave speeds) --- */
	{
		postype vmin = vnL < vnR ? vnL : vnR;
		postype vmax = vnL > vnR ? vnL : vnR;
		S_L = vmin - cmax;
		S_R = vmax + cmax;
		postype rho_wt_L = rhoL * (S_L - vnL);   /* ≤ 0 */
		postype rho_wt_R = rhoR * (S_R - vnR);   /* ≥ 0 */
		postype denom = rho_wt_L - rho_wt_R;     /* ≤ 0 */
		if(fabs(denom) > tiny){
			S_M = ((pR - pL) + rho_wt_L*vnL - rho_wt_R*vnR) / denom;
			P_M = (pL*rho_wt_R - pR*rho_wt_L + rho_wt_L*rho_wt_R*(vnR - vnL))
			      / (rho_wt_R - rho_wt_L);
			if(P_M > 0 && !isnan(P_M) && !isinf(P_M)){
				*pstar = P_M; *vnstar = S_M; return;
			}
		}
	}

	/* --- Fallback 1: Roe-averaged wave speeds + HLLC --- */
	{
		postype sqL = sqrt(rhoL), sqR = sqrt(rhoR);
		postype sq_inv = 1.0/(sqL + sqR + tiny);
		postype vn_roe = (sqL*vnL + sqR*vnR) * sq_inv;
		/* Enthalpy per unit mass (normal-direction only — 1D Roe slice):
		 *   h = γp/((γ-1)ρ) + 0.5·vₙ² */
		postype h_L = Gamma*pL/((Gamma - 1.0)*rhoL) + 0.5*vnL*vnL;
		postype h_R = Gamma*pR/((Gamma - 1.0)*rhoR) + 0.5*vnR*vnR;
		postype h_roe = (sqL*h_L + sqR*h_R) * sq_inv;
		postype c2_roe = (Gamma - 1.0) * (h_roe - 0.5*vn_roe*vn_roe);
		if(c2_roe < tiny) c2_roe = tiny;
		postype c_roe = sqrt(c2_roe);

		postype srA = vnR + cR, srB = vn_roe + c_roe;
		postype slA = vnL - cL, slB = vn_roe - c_roe;
		S_R = srA > srB ? srA : srB;
		S_L = slA < slB ? slA : slB;

		postype rho_wt_R =  rhoR * (S_R - vnR);   /* ≥ 0 */
		postype rho_wt_L = -rhoL * (S_L - vnL);   /* ≥ 0 (sign flip) */
		postype denom = rho_wt_R + rho_wt_L;
		if(fabs(denom) > tiny){
			S_M = (rho_wt_R*vnR + rho_wt_L*vnL + (pL - pR)) / denom;
			P_M = rhoL*(vnL - S_L)*(vnL - S_M) + pL;
			if(P_M > 0 && !isnan(P_M) && !isinf(P_M)){
				*pstar = P_M; *vnstar = S_M; return;
			}
		}
	}

	/* --- Last resort: Primitive-variable + Rusanov-like bounds --- */
	{
		P_M = 0.5*((pL + pR) + (vnL - vnR)*0.25*(rhoL + rhoR)*(cL + cR));
		S_M = 0.5*(vnR + vnL) + 2.0*(pL - pR)/((rhoL + rhoR)*(cL + cR) + tiny);
		postype a1 = fabs(vnL - cL), a2 = fabs(vnR - cR);
		postype a3 = fabs(vnL + cL), a4 = fabs(vnR + cR);
		postype S_plus = a1;
		if(a2 > S_plus) S_plus = a2;
		if(a3 > S_plus) S_plus = a3;
		if(a4 > S_plus) S_plus = a4;
		if(S_M < -S_plus) S_M = -S_plus;
		if(S_M >  S_plus) S_M =  S_plus;
		if(P_M < tiny)    P_M = tiny;
		*pstar = P_M; *vnstar = S_M;
	}
}

/* ================================================================
 *  hllc_face_2d_rest_frame: HLLC in the face rest frame (Arepo-style)
 *
 *  Boost the normal velocities into the face frame w_n (face moves
 *  with velocity w in the lab frame), solve HLLC there, then unboost.
 *  Pressure is Galilean-invariant, so p_star is returned unchanged.
 *  The normal star velocity is returned in the lab frame.
 *
 *  Key property (Springel 2010 §32): for Lagrangian particles where
 *  w_ij = (v_i + v_j)/2 is close to both v_i and v_j, the face-frame
 *  relative velocities are small, so HLLC dissipation is small and
 *  contact discontinuities do not suffer from the "fake compression"
 *  artifact seen with lab-frame Godunov on moving meshes.
 * ================================================================ */
static inline void hllc_face_2d_rest_frame(
		postype rhoL, postype pL, postype vnL_lab, postype cL,
		postype rhoR, postype pR, postype vnR_lab, postype cR,
		postype wn,
		postype Gamma,
		postype *pstar, postype *vnstar_lab)
{
	postype vnL = vnL_lab - wn;
	postype vnR = vnR_lab - wn;
	postype pst, vnst;
	hllc_face_2d(rhoL, pL, vnL, cL,
	             rhoR, pR, vnR, cR,
	             Gamma, &pst, &vnst);
	*pstar       = pst;        /* pressure is frame-invariant */
	*vnstar_lab  = vnst + wn;  /* boost back to lab frame */
}

/* ================================================================
 *  update_alpha_cd_2d: Cullen-Dehnen (2010) viscosity switch
 *  Called once per full RK4 timestep after final state combination.
 * ================================================================ */
static void update_alpha_cd_2d(SimParameters *simpar, postype dt){
	/* Stride-aware access: honor TVORORK4_DDINFO n_size in case future
	   extensions append fields beyond Stress. */
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw = (char*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype cd_amax = GAS_CDAMAX(simpar);
	postype cd_ell  = GAS_CDELL(simpar);
	postype cd_amin = GAS_CDAMIN(simpar);

	/* Revision 4 defensive guard: skip if CD10 is disabled or dt is
	 * invalid (happens on first integrator call before dt estimation
	 * or if parameters are corrupt). Prevents NaN from divisions. */
	if(cd_amax <= 0 || cd_ell <= 0 || dt <= 0) return;

	int i;
	postype d_amin = 1e30, d_amax = -1e30, d_asum = 0.0;
	postype d_Amax = 0.0, d_vsmax = 0.0;
	int d_vs_idx = -1, d_A_idx = -1;
	long d_nfloor = 0, d_ncap = 0, d_nact = 0;
	postype d_Vmin = 1e30, d_rhomax = 0.0, d_w2min = 1e30, d_csmax = 0.0;
	int d_V_idx = -1, d_rho_idx = -1, d_w2_idx = -1, d_cs_idx = -1;
	postype d_vmax = 0.0, d_accmax = 0.0;  /* SHOCK_DIAG_VMAX / SHOCK_DIAG_AMAX tracking */
	int d_v_idx = -1, d_acc_idx = -1;
	for(i=0;i<nbp;i++){
		treevorostressrk4particletype *bpi =
			(treevorostressrk4particletype*)(bp_raw + i*p_size);
		postype h = sqrt(bpi->volume);
		postype A = fmax(0.0, -(bpi->stress.divv - bpi->stress.divv_old) / dt);
		postype vs = bpi->stress.vsig_max;
		postype alpha_loc = cd_amax * h*h * A / (vs*vs + h*h * A + 1e-30);
		postype tau = h / (2.0 * cd_ell * vs + 1e-30);
		if(alpha_loc > bpi->stress.alpha_cd)
			bpi->stress.alpha_cd = alpha_loc;
		else
			bpi->stress.alpha_cd = alpha_loc + (bpi->stress.alpha_cd - alpha_loc) * exp(-dt/tau);
		if(bpi->stress.alpha_cd < cd_amin) bpi->stress.alpha_cd = cd_amin;
		if(bpi->stress.alpha_cd > cd_amax) bpi->stress.alpha_cd = cd_amax;
		postype a = bpi->stress.alpha_cd;
		if(a < d_amin) d_amin = a;
		if(a > d_amax) d_amax = a;
		d_asum += a;
		if(a <= cd_amin + 1e-9*(cd_amax+1e-30)) d_nfloor++;
		else if(a >= cd_amax - 1e-9*(cd_amax+1e-30)) d_ncap++;
		else d_nact++;
		if(A > d_Amax) { d_Amax = A; d_A_idx = i; }
		if(vs > d_vsmax) { d_vsmax = vs; d_vs_idx = i; }
		if(bpi->volume < d_Vmin) { d_Vmin = bpi->volume; d_V_idx = i; }
		if(bpi->den    > d_rhomax){ d_rhomax = bpi->den; d_rho_idx = i; }
		if(bpi->w2     < d_w2min){ d_w2min = bpi->w2; d_w2_idx = i; }
		if(bpi->csound > d_csmax){ d_csmax = bpi->csound; d_cs_idx = i; }
		/* Velocity / acceleration runaway diagnostics */
		{
			postype vsq = (postype)bpi->vx*(postype)bpi->vx + (postype)bpi->vy*(postype)bpi->vy;
			postype accsq = (postype)bpi->ax*(postype)bpi->ax + (postype)bpi->ay*(postype)bpi->ay;
			if(vsq > d_vmax){ d_vmax = vsq; d_v_idx = i; }
			if(accsq > d_accmax){ d_accmax = accsq; d_acc_idx = i; }
		}
		bpi->stress.divv_old = bpi->stress.divv;
		bpi->stress.vsig_max = 0;
	}
	d_vmax = sqrt(d_vmax);
	d_accmax = sqrt(d_accmax);
	{
		postype g_amin, g_amax, g_asum, g_Amax, g_vsmax;
		long g_nfloor, g_ncap, g_nact, g_nbp = nbp;
		MPI_Allreduce(&d_amin, &g_amin, 1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
		MPI_Allreduce(&d_amax, &g_amax, 1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		MPI_Allreduce(&d_asum, &g_asum, 1, MPI_POSTYPE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&d_Amax, &g_Amax, 1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		MPI_Allreduce(&d_vsmax, &g_vsmax, 1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		MPI_Allreduce(&d_nfloor, &g_nfloor, 1, MPI_LONG, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&d_ncap, &g_ncap, 1, MPI_LONG, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&d_nact, &g_nact, 1, MPI_LONG, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(MPI_IN_PLACE, &g_nbp, 1, MPI_LONG, MPI_SUM, MPI_COMM(simpar));
		if(MYID(simpar)==0)
			fprintf(stderr,"[ALPHA_CD] dt=%.4e mean=%.4e min=%.4e max=%.4e Amax=%.4e vsmax=%.4e floor=%ld cap=%ld act=%ld N=%ld\n",
				(double)dt,(double)(g_asum/(g_nbp+1e-30)),(double)g_amin,(double)g_amax,
				(double)g_Amax,(double)g_vsmax,g_nfloor,g_ncap,g_nact,g_nbp);
	}
	/* Identify particles achieving global max vsig and max A.
	 * Print their full state to localize the dt-collapse pathology. */
	{
		struct { double val; int rnk; } loc, glo;
		loc.val = (double)d_vsmax; loc.rnk = MYID(simpar);
		MPI_Allreduce(&loc, &glo, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM(simpar));
		if(MYID(simpar) == glo.rnk && d_vs_idx >= 0) {
			treevorostressrk4particletype *bpw =
				(treevorostressrk4particletype*)(bp_raw + d_vs_idx*p_size);
			fprintf(stderr,"[ALPHA_CD_TOPV] rnk=%d idx=%d x=%.6e y=%.6e "
				"den=%.4e P=%.4e V=%.4e cs=%.4e m=%.4e divv=%.4e divvo=%.4e a=%.4e\n",
				MYID(simpar), d_vs_idx, (double)bpw->x, (double)bpw->y,
				(double)bpw->den, (double)bpw->pressure, (double)bpw->volume,
				(double)bpw->csound, (double)bpw->mass,
				(double)bpw->stress.divv, (double)bpw->stress.divv_old,
				(double)bpw->stress.alpha_cd);
		}
		loc.val = (double)d_Amax; loc.rnk = MYID(simpar);
		MPI_Allreduce(&loc, &glo, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM(simpar));
		if(MYID(simpar) == glo.rnk && d_A_idx >= 0) {
			treevorostressrk4particletype *bpw =
				(treevorostressrk4particletype*)(bp_raw + d_A_idx*p_size);
			fprintf(stderr,"[ALPHA_CD_TOPA] rnk=%d idx=%d x=%.6e y=%.6e "
				"den=%.4e P=%.4e V=%.4e cs=%.4e m=%.4e divv=%.4e divvo=%.4e a=%.4e\n",
				MYID(simpar), d_A_idx, (double)bpw->x, (double)bpw->y,
				(double)bpw->den, (double)bpw->pressure, (double)bpw->volume,
				(double)bpw->csound, (double)bpw->mass,
				(double)bpw->stress.divv, (double)bpw->stress.divv_old,
				(double)bpw->stress.alpha_cd);
		}
	}
	/* SHOCK_DIAG: track runaway candidates (V_min, rho_max, w2_min, cs_max).
	 * Used to diagnose dt-collapse mechanism in strong-shock tests. */
	{
		postype g_Vmin, g_rhomax, g_w2min, g_csmax;
		MPI_Allreduce(&d_Vmin,   &g_Vmin,   1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
		MPI_Allreduce(&d_rhomax, &g_rhomax, 1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		MPI_Allreduce(&d_w2min,  &g_w2min,  1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
		MPI_Allreduce(&d_csmax,  &g_csmax,  1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		if(MYID(simpar)==0)
			fprintf(stderr,"[SHOCK_DIAG] dt=%.4e Vmin=%.4e rho_max=%.4e w2_min=%.4e cs_max=%.4e\n",
				(double)dt,(double)g_Vmin,(double)g_rhomax,(double)g_w2min,(double)g_csmax);

		/* Print state of V_min particle (smallest cell — runaway compression) */
		struct { double val; int rnk; } loc, glo;
		loc.val = -((double)d_Vmin); loc.rnk = MYID(simpar);
		MPI_Allreduce(&loc, &glo, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM(simpar));
		if(MYID(simpar) == glo.rnk && d_V_idx >= 0) {
			treevorostressrk4particletype *bpw =
				(treevorostressrk4particletype*)(bp_raw + d_V_idx*p_size);
			fprintf(stderr,"[SHOCK_DIAG_VMIN] rnk=%d idx=%d x=%.6e y=%.6e "
				"V=%.4e den=%.4e P=%.4e cs=%.4e w2=%.4e w2ceil=%.4e divv=%.4e a_cd=%.4e\n",
				MYID(simpar), d_V_idx, (double)bpw->x, (double)bpw->y,
				(double)bpw->volume, (double)bpw->den, (double)bpw->pressure,
				(double)bpw->csound, (double)bpw->w2, (double)bpw->w2ceil,
				(double)bpw->stress.divv, (double)bpw->stress.alpha_cd);
		}
		/* Print state of rho_max particle */
		loc.val = (double)d_rhomax; loc.rnk = MYID(simpar);
		MPI_Allreduce(&loc, &glo, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM(simpar));
		if(MYID(simpar) == glo.rnk && d_rho_idx >= 0) {
			treevorostressrk4particletype *bpw =
				(treevorostressrk4particletype*)(bp_raw + d_rho_idx*p_size);
			fprintf(stderr,"[SHOCK_DIAG_RHOMAX] rnk=%d idx=%d x=%.6e y=%.6e "
				"V=%.4e den=%.4e P=%.4e cs=%.4e w2=%.4e w2ceil=%.4e divv=%.4e a_cd=%.4e\n",
				MYID(simpar), d_rho_idx, (double)bpw->x, (double)bpw->y,
				(double)bpw->volume, (double)bpw->den, (double)bpw->pressure,
				(double)bpw->csound, (double)bpw->w2, (double)bpw->w2ceil,
				(double)bpw->stress.divv, (double)bpw->stress.alpha_cd);
		}
		/* Velocity / acceleration global maxima — root-cause for vsig CFL collapse */
		postype g_vmax, g_accmax;
		MPI_Allreduce(&d_vmax,   &g_vmax,   1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		MPI_Allreduce(&d_accmax, &g_accmax, 1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		if(MYID(simpar)==0)
			fprintf(stderr,"[SHOCK_DIAG_KIN] dt=%.4e vmax=%.4e accmax=%.4e\n",
				(double)dt, (double)g_vmax, (double)g_accmax);

		/* Print state of v_max particle (highest |v| globally) */
		loc.val = (double)d_vmax; loc.rnk = MYID(simpar);
		MPI_Allreduce(&loc, &glo, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM(simpar));
		if(MYID(simpar) == glo.rnk && d_v_idx >= 0) {
			treevorostressrk4particletype *bpw =
				(treevorostressrk4particletype*)(bp_raw + d_v_idx*p_size);
			fprintf(stderr,"[SHOCK_DIAG_VMAX] rnk=%d idx=%d x=%.6e y=%.6e "
				"vx=%.4e vy=%.4e ax=%.4e ay=%.4e V=%.4e den=%.4e P=%.4e cs=%.4e m=%.4e\n",
				MYID(simpar), d_v_idx, (double)bpw->x, (double)bpw->y,
				(double)bpw->vx, (double)bpw->vy,
				(double)bpw->ax, (double)bpw->ay,
				(double)bpw->volume, (double)bpw->den, (double)bpw->pressure,
				(double)bpw->csound, (double)bpw->mass);
		}
		/* Print state of acc_max particle (highest |a|) — predicts next-step v jump */
		loc.val = (double)d_accmax; loc.rnk = MYID(simpar);
		MPI_Allreduce(&loc, &glo, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM(simpar));
		if(MYID(simpar) == glo.rnk && d_acc_idx >= 0) {
			treevorostressrk4particletype *bpw =
				(treevorostressrk4particletype*)(bp_raw + d_acc_idx*p_size);
			fprintf(stderr,"[SHOCK_DIAG_AMAX] rnk=%d idx=%d x=%.6e y=%.6e "
				"vx=%.4e vy=%.4e ax=%.4e ay=%.4e V=%.4e den=%.4e P=%.4e cs=%.4e m=%.4e\n",
				MYID(simpar), d_acc_idx, (double)bpw->x, (double)bpw->y,
				(double)bpw->vx, (double)bpw->vy,
				(double)bpw->ax, (double)bpw->ay,
				(double)bpw->volume, (double)bpw->den, (double)bpw->pressure,
				(double)bpw->csound, (double)bpw->mass);
		}
	}
}

/* ================================================================
 *  getAccVoro2DBlend_impl: Inner implementation of blended force.
 * ================================================================ */
/* Face-ends with d < d_c on the latest force evaluation. Each interior
 * face is seen by both owners, so a shared pair contributes two. */
long long gfs_pair_face_ends = 0;

/* GFS_FACE_AUDIT=1 (diagnostic, 1 rank CPU blend): record, for every real
 * face end, the energy flux -p_f u_face.dS that enters dte, and after the
 * force loop pair the two ends of each face (keyed by particle index).
 * Energy is conserved only if p_f and u_face are single-valued, i.e. the two
 * ends sum to zero. Prints [FAUD] per force call: faces paired, ends with
 * no partner, sum and sum|.| of the mismatch, split by face type. */
#define FAUD_MAX 48
static int gfs_faud_on(void){
	static int on = -1;
	if(on < 0){ const char *s = getenv("GFS_FACE_AUDIT"); on = (s && atoi(s) > 0) ? 1 : 0; }
	return on;
}
static size_t faud_cap = 0;
static int *faud_n = NULL;
static long *faud_j = NULL;
static double *faud_f = NULL, *faud_p = NULL, *faud_u = NULL;
static int *faud_fl = NULL;
static void faud_prepare(treevorork4particletype *bp0, size_t stride, int nbp){
	size_t mx = 0; int i;
	for(i=0;i<nbp;i++){
		treevorork4particletype *b = (treevorork4particletype*)((char*)bp0 + (size_t)i*stride);
		size_t k = (size_t)PINDX(b);
		if(k + 1 > mx) mx = k + 1;
	}
	if(mx > faud_cap){
		faud_cap = mx + mx/4 + 16;
		faud_n  = (int*)realloc(faud_n, faud_cap*sizeof(int));
		faud_j  = (long*)realloc(faud_j, faud_cap*FAUD_MAX*sizeof(long));
		faud_f  = (double*)realloc(faud_f, faud_cap*FAUD_MAX*sizeof(double));
		faud_p  = (double*)realloc(faud_p, faud_cap*FAUD_MAX*sizeof(double));
		faud_u  = (double*)realloc(faud_u, faud_cap*FAUD_MAX*sizeof(double));
		faud_fl = (int*)realloc(faud_fl, faud_cap*FAUD_MAX*sizeof(int));
	}
	memset(faud_n, 0, faud_cap*sizeof(int));
}
/* flags: 1 riemann_vstar (extreme face), 2 phase1 cell-centred HLL,
 * 4 pair pressure on, 8 pair charge cap bound, 16 face charge cap bound */
static void faud_match(int call){
	size_t s; int k, m;
	long npair = 0, nmiss = 0, nover = 0;
	double sum = 0, sabs = 0, msum = 0, dmax = 0, fabs_tot = 0;
	double sabs_fl[5] = {0,0,0,0,0}, sabs_plain = 0;
	double pmx_i = 0, pmx_j = 0, umx_i = 0, umx_j = 0; int flmx = 0; long imx = -1, jmx = -1;
	for(s=0;s<faud_cap;s++){
		if(faud_n[s] > FAUD_MAX){ nover++; }
		int ns = faud_n[s] < FAUD_MAX ? faud_n[s] : FAUD_MAX;
		for(k=0;k<ns;k++){
			size_t a = s*FAUD_MAX + k;
			long j = faud_j[a];
			fabs_tot += fabs(faud_f[a]);
			if(j < 0 || (size_t)j >= faud_cap){ nmiss++; msum += faud_f[a]; continue; }
			int nj = faud_n[j] < FAUD_MAX ? faud_n[j] : FAUD_MAX, found = -1;
			for(m=0;m<nj;m++) if(faud_j[(size_t)j*FAUD_MAX + m] == (long)s){ found = m; break; }
			if(found < 0){ nmiss++; msum += faud_f[a]; continue; }
			if((long)s > j) continue;
			size_t b = (size_t)j*FAUD_MAX + found;
			double d = faud_f[a] + faud_f[b];
			int fl = faud_fl[a] | faud_fl[b];
			npair++; sum += d; sabs += fabs(d);
			int q, any = 0;
			for(q=0;q<5;q++) if(fl & (1<<q)){ sabs_fl[q] += fabs(d); any = 1; }
			if(!any) sabs_plain += fabs(d);
			if(fabs(d) > dmax){ dmax = fabs(d); pmx_i = faud_p[a]; pmx_j = faud_p[b];
				umx_i = faud_u[a]; umx_j = faud_u[b]; flmx = fl; imx = (long)s; jmx = j; }
		}
	}
	fprintf(stderr, "[FAUD] call=%d faces=%ld sum|f|=%.3e mismatch_sum=%.3e mismatch_abs=%.3e unpaired=%ld unpaired_sum=%.3e over=%ld abs[vstar]=%.2e abs[p1]=%.2e abs[pair]=%.2e abs[paircap]=%.2e abs[facecap]=%.2e abs[plain]=%.2e max=%.3e i=%ld j=%ld fl=%d p=%.6e/%.6e uA=%.6e/%.6e\n",
		call, npair, fabs_tot, sum, sabs, nmiss, msum, nover,
		sabs_fl[0], sabs_fl[1], sabs_fl[2], sabs_fl[3], sabs_fl[4], sabs_plain,
		dmax, imx, jmx, flmx, pmx_i, pmx_j, umx_i, umx_j);
}

static double getAccVoro2DBlend_impl(SimParameters *simpar, postype xmin, postype ymin,
		postype xmax, postype ymax,
		postype OrderOfAccuracy, postype Courant, postype Gamma,
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *)){
	static int s_force_call = 0;
	s_force_call++;
	gfs_pair_face_ends = 0;
	/* Diagnostic call thresholds.  Defaults catch NP=2 OMP=8 (call=752);
	 * env vars EUNHA_DBG_LO/HI let solo (call=464) reuse same code without
	 * spamming the larger-NP logs. */
	static int s_dbg_lo = -1, s_dbg_hi = -1;
	if(s_dbg_lo < 0){
		const char *lo = getenv("EUNHA_DBG_LO");
		const char *hi = getenv("EUNHA_DBG_HI");
		s_dbg_lo = lo ? atoi(lo) : 750;
		s_dbg_hi = hi ? atoi(hi) : 999999;
	}
	int do_iy_dbg = (s_force_call >= s_dbg_lo && s_force_call <= s_dbg_hi);
	int do_i_dbg  = (s_force_call >= s_dbg_lo+2 && s_force_call <= s_dbg_hi);
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d gamma impl entry call=%d\n", MYID(simpar), s_force_call); fflush(stderr); }
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype Dtime = 1.e10;
	int nx = NX(simpar);
	int av_mode = GAS_AVMODE(simpar);
	int use_muscl = GAS_USEMUSCL(simpar);
	postype cd_amax = GAS_CDAMAX(simpar);
	postype blend_theta = GAS_BLENDTHETA(simpar);
	postype nu_phys = GAS_VISCOSITY(simpar);
	postype prandtl = GAS_PRANDTL(simpar);

	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;
	int mx = BASICCELL_MX(simpar);
	int my = BASICCELL_MY(simpar);

	postype dtold = GAS_dtold(simpar);
	/* Read before the OpenMP region. */
	int lag_rot = gfs_laguerre_rotation_on() || gfs_dynw2_active;
	int vaud_on_l = gfs_vaud_on();
	if(vaud_on_l){
		size_t max_id = 0;
		for(int ii=0; ii<nbp; ii++){
			size_t id = (size_t)PINDX(bp+ii);
			if(id > max_id) max_id = id;
		}
		vaud_ensure(max_id);
		for(int ii=0; ii<nbp; ii++) vaud_rate[(size_t)PINDX(bp+ii)] = 0;
	}
	if(sedov_lagvol_on() && sedov_phase1_on() && use_muscl){
		size_t max_id = 0;
		for(int ii=0; ii<nbp; ii++){
			size_t id = (size_t)PINDX(bp+ii);
			if(id > max_id) max_id = id;
		}
		if(lag_vt_at(max_id)){
			for(int ii=0; ii<nbp; ii++)
				lag_sw[(size_t)PINDX(bp+ii)] = 0;
			lag_sw_ready = 1;
		}
	}

	/* Monaghan AV parameters (used when av_mode==0) */
	float alphavis = GAS_AlphaVis(simpar);
	float betavis = GAS_BetaVis(simpar);
	float etavis = GAS_ETAVIS(simpar) * Lx/NX(simpar);
	float epsvis = GAS_EPSVIS(simpar);

	int iy;
	if(gfs_faud_on()) faud_prepare(VORORK4_TBP(simpar), TVORORK4_DDINFO(simpar)[0].n_size, VORO_NP(simpar));
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d gamma1 before OMP loop mx=%d my=%d call=%d\n",MYID(simpar),mx,my,s_force_call); fflush(stderr); }
#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
	for(iy=1;iy<my-1;iy++){
		if(do_iy_dbg){
#pragma omp critical (iy_dbg_in)
			{ fprintf(stderr,"[FORCE_DBG] r%d iy=%d in call=%d\n", MYID(simpar), iy, s_force_call); fflush(stderr); }
		}
		int mp=4000;
		Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		int ix;
		for(ix=1;ix<mx-1;ix++){
			if(do_iy_dbg){
#pragma omp critical (ix_dbg)
				{ fprintf(stderr,"[FORCE_DBG] r%d ix=%d iy=%d call=%d\n", MYID(simpar), ix, iy, s_force_call); fflush(stderr); }
			}
			int np;
			treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
			int nneigh;
			Voro2D_point *neighbors = find2DNeighboringBP(simpar,ix,iy,&nneigh);
			Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
			int i;
			for(i=0;i<np;i++){
				if(do_i_dbg){
#pragma omp critical (i_dbg_in)
					{ fprintf(stderr,"[FORCE_DBG] r%d ix=%d iy=%d i=%d/%d call=%d enter\n", MYID(simpar), ix, iy, i, np, s_force_call); fflush(stderr); }
				}
				treevorork4particletype *ibp_rk4 = p[i].bp;

				Voro2D_point center;
				center.x = p[i].x;
				center.y = p[i].y;
				center.indx = PINDX(p+i);
				center.csound = p[i].csound;
				center.w2 = p[i].w2;

				treevorostressrk4particletype *ibp = (treevorostressrk4particletype*)ibp_rk4;
				ibp_rk4->dt = 1.e10;

				/* Universal pre-FindVC sentinel dump (rate-limited).
				 * Captures exact center+pressure/den state for every entered
				 * cell at call=752, so we know what was about to be tessellated
				 * if FindVC SIGSEGVs. */
				if(do_i_dbg){
#pragma omp critical (i_dbg_dump)
					{
						static int s_dump_n = 0;
						s_dump_n++;
						if(s_dump_n <= 5000){
							fprintf(stderr,"[DUMP] n=%d r%d ix=%d iy=%d i=%d call=%d c=(%g,%g) indx=%lld w2=%g cs=%g P=%g den=%g K=%g nn=%d\n",
								s_dump_n, MYID(simpar), ix, iy, i, s_force_call,
								(double)center.x, (double)center.y, (long long)center.indx,
								(double)center.w2, (double)center.csound,
								(double)ibp->pressure, (double)ibp->den,
								(double)ibp->stress.K, nneigh);
							fflush(stderr);
						}
					}
				}

				int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
				/* === Adaptive expansion (Fix B for negative-upperrelated SIGSEGV) ===
				 * If FindVC left any active corner with negative upperrelated
				 * or lowerrelated (= sentinel from Voro2D_InitializeCorner that
				 * was never replaced by a real candidate during cell construction
				 * because no particle exists in that angular sector within the
				 * 3x3 stencil), retry with progressively larger radii.  Save
				 * cell-level pointers so the next i-iteration restores them. */
				Voro2D_point *neighbors_e = NULL, *neighwork_e = NULL;
				int nneigh_e = 0;
				Voro2D_point *neighbors_save = neighbors;
				Voro2D_point *neighwork_save = neighwork;
				int nneigh_save = nneigh;
				int adapt_R = 1;
				if(Voro2D_HasUnassignedCorner(vorocorner, ip)){
					int R;
					for(R=2; R<=4; R++){
						if(neighbors_e){ free(neighbors_e); free(neighwork_e); neighbors_e=NULL; neighwork_e=NULL; }
						neighbors_e = searchCellRk4Neighbors2D_R(simpar, ix, iy, R, &nneigh_e);
						neighwork_e = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh_e);
						ip = Voro2D_FindVC(&center, neighbors_e, neighwork_e, nneigh_e, vorocorner, mp, boxsize);
						if(!Voro2D_HasUnassignedCorner(vorocorner, ip)){
							neighbors = neighbors_e;
							neighwork = neighwork_e;
							nneigh = nneigh_e;
							adapt_R = R;
							break;
						}
					}
					if(R > 4){
						fprintf(stderr,"[VORO_ADAPT] r%d cell(%d,%d) i=%d call=%d failed at R=4 nneigh=%d (band-aid fallback engaged)\n",
							MYID(simpar), ix, iy, i, s_force_call, nneigh_e);
						fflush(stderr);
						if(neighbors_e){
							neighbors = neighbors_e;
							neighwork = neighwork_e;
							nneigh = nneigh_e;
							adapt_R = R;
						}
					}
				}
				if(do_i_dbg){
#pragma omp critical (i_dbg_vc)
					{ fprintf(stderr,"[FORCE_DBG] r%d ix=%d iy=%d i=%d call=%d post-FindVC ip=%d nneigh=%d R=%d\n",
						MYID(simpar), ix, iy, i, s_force_call, ip, nneigh, adapt_R); fflush(stderr); }
				}
				postype ibp_vx = ibp->vx;
				postype ibp_vy = ibp->vy;
				postype ibp_csound = ibp->csound;
				postype ibp_pressure = ibp->pressure;
				postype ibp_den = ibp->den;

				Voro2D_Corner *tmp,*tmp2;
				tmp = vorocorner;
				double die, dte, dke, fx, fy, dvb = 0;
				die = dte = dke = fx = fy = 0;
				/* Dissipative-only energy rate for entropy variable K=P/rho^gamma:
				 * accumulates ONLY viscous heating and heat conduction, NOT
				 * adiabatic pressure work (which preserves K).  See Springel &
				 * Hernquist 2002 MNRAS 333, 649. */
				double dK_diss = 0;
				postype dK_pdv_factor = (postype)GAS_DKPDVFACTOR(simpar);
				/* XSPH face-area-weighted velocity offset accumulator
				 * (real-neighbor faces only; ghost mirrors excluded). */
				double xsph_vx_acc = 0, xsph_vy_acc = 0, xsph_w_acc = 0;
				/* Hyperviscosity Pass 2: biharm_v_i = (1/V_i) Σ A_ij (lap_v_j-lap_v_i)/d_ij */
				double biharm_vx_acc = 0, biharm_vy_acc = 0;
				int corner_n = 0;
				int do_face_dbg = (do_i_dbg && ix==31 && iy==32 && i==4 && s_force_call==464);
				do {
					corner_n++;
					if(do_face_dbg){
#pragma omp critical (face_dbg)
						{ fprintf(stderr,"[FACE] r%d call=%d corner=%d tmp=%p upperrel=%d upperlink=%p nneigh=%d\n",
							MYID(simpar), s_force_call, corner_n, (void*)tmp, tmp->upperrelated, (void*)tmp->upperlink, nneigh); fflush(stderr); }
					}
					if(tmp->upperrelated >= 0){
						if(tmp->upperrelated >= nneigh){
							fprintf(stderr,"[GUARD] r%d ix=%d iy=%d i=%d call=%d upperrelated=%d nneigh=%d OOB!\n",
								MYID(simpar), ix, iy, i, s_force_call, tmp->upperrelated, nneigh);
							fflush(stderr);
							tmp = tmp->upperlink;
							continue;
						}
						if(neighwork[tmp->upperrelated].bp == NULL){
							fprintf(stderr,"[GUARD] r%d ix=%d iy=%d i=%d call=%d upperrelated=%d bp=NULL!\n",
								MYID(simpar), ix, iy, i, s_force_call, tmp->upperrelated);
							fflush(stderr);
							tmp = tmp->upperlink;
							continue;
						}
						treevorostressrk4particletype *jbp = (treevorostressrk4particletype*)(neighwork[tmp->upperrelated].bp);
						if(do_face_dbg){
#pragma omp critical (face_dbg)
							{ fprintf(stderr,"[FACE] r%d call=%d corner=%d jbp=%p pre-deref upperrel=%d\n",
								MYID(simpar), s_force_call, corner_n, (void*)jbp, tmp->upperrelated); fflush(stderr); }
						}
						int jbp_is_ghost = (PINDX((treevorork4particletype*)jbp) == MAX_INDEX);
						postype jbp_vx = jbp->vx;
						postype jbp_vy = jbp->vy;
						postype jbp_csound = jbp->csound;
						postype jbp_pressure = jbp->pressure;
						postype jbp_den = jbp->den;
						if(do_face_dbg){
#pragma omp critical (face_dbg)
							{ fprintf(stderr,"[FACE] r%d call=%d corner=%d jbp loaded ghost=%d vx=%g vy=%g cs=%g P=%g den=%g K=%g\n",
								MYID(simpar), s_force_call, corner_n, jbp_is_ghost,
								(double)jbp_vx, (double)jbp_vy, (double)jbp_csound,
								(double)jbp_pressure, (double)jbp_den, (double)jbp->stress.K); fflush(stderr); }
						}

						/* Face geometry */
						tmp2 = tmp->upperlink;
						Voro2D_point line;
						line.x = tmp2->x - tmp->x;
						line.y = tmp2->y - tmp->y;
						Voro2D_point dS = voro2D_norm(&line);
						postype facearea = Vec2DLength(tmp,tmp2);
						dS.x = facearea*dS.x;
						dS.y = facearea*dS.y;

						/* XSPH accumulation: face-area weighted velocity
						 * difference. Skip ghost faces — wall mirrors hold
						 * reflected v that would pull particles off-axis. */
						if(!jbp_is_ghost){
							xsph_vx_acc += facearea * (jbp_vx - ibp_vx);
							xsph_vy_acc += facearea * (jbp_vy - ibp_vy);
							xsph_w_acc  += facearea;
						}

						/* Inter-particle direction */
						Voro2D_point dr = EunhaVec2DSub((treevorork4particletype*)jbp, ibp_rk4);
						postype dramp = sqrt(Vec2DDotP(&dr, &dr));
						Voro2D_point er;
						er.x = dr.x/dramp;
						er.y = dr.y/dramp;

						/* Hyperviscosity Pass 2: accumulate A_face/d_ij × Δlap_v
						 * Real-neighbor faces only; ghost mirrors excluded. */
						if(!jbp_is_ghost && dramp > 0){
							postype invd_bh = facearea / dramp;
							biharm_vx_acc += invd_bh * (jbp->stress.lap_vx - ibp->stress.lap_vx);
							biharm_vy_acc += invd_bh * (jbp->stress.lap_vy - ibp->stress.lap_vy);
						}

						postype pi_total;
						postype tau_dot_dS_x = 0, tau_dot_dS_y = 0;
						int phase1_extreme = 0;
						postype phase1_vn = 0, phase1_nx = 0, phase1_ny = 0;
						int riemann_vstar = 0;
						int faud_flags = 0;
						const int geom_fv = gfs_geom_fv_on() || gfs_dynw2_active;
						postype riemann_vn = 0, riemann_nx = 0, riemann_ny = 0;
						int hard_wall = 0;
						postype hard_nx = 0, hard_ny = 0;
						/* Fix A+B: dissipative AV pressure extracted from pi_total.
						 * Sum of (Monaghan AV + CD10 + HLLC-jump-excess) ≥ 0 when active.
						 * Used downstream to compute pair-symmetric ε_AV ≥ 0 heating. */
						postype p_av_for_heat = 0;

						if(av_mode == 0 && nu_phys <= 0){
							/* Original Monaghan AV path (no NS stress) */
							postype pi = VoroRK4_Pressure2D(
									ibp_pressure, jbp_pressure, tmp, neighwork, simpar, RT);

							Voro2D_point uij;
							uij.x = jbp_vx - ibp_vx;
							uij.y = jbp_vy - ibp_vy;
							postype rvel = Vec2DDotP(&er, &uij);
							if(rvel < 0){
								postype wcomp = sqrt(ibp_rk4->w2)+sqrt(((treevorork4particletype*)jbp)->w2);
								postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
								postype drampScale = dramp/scaleFactor;
								postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
								postype meanden = 0.5*(ibp_den + jbp_den);
								postype meanCsound = 0.5*(ibp_csound + jbp_csound);
								pi = pi + (-alphavis*meanCsound*mu + betavis*mu*mu)*meanden;
							}
							pi_total = pi;

						} else if(jbp_is_ghost) {
							/* Cylinder mirror: reflective Riemann. The ghost is the
							 * mirror state, so the contact sits on the wall and p*
							 * is the wall pressure. Flat-wall ghosts stay on M(n,m);
							 * HLLC there sees a fake collision when the face normal
							 * is not the wall normal. */
							postype gnx, gny;
							if(cyl_wall_query(jbp->x, jbp->y, &gnx, &gny)){
								postype pst, vnst;
								postype vnL = ibp_vx*er.x + ibp_vy*er.y;
								postype vnR = jbp_vx*er.x + jbp_vy*er.y;
								hllc_face_2d_rest_frame(
										ibp_den, ibp_pressure, vnL, ibp_csound,
										jbp_den, jbp_pressure, vnR, jbp_csound,
										(postype)0, Gamma, &pst, &vnst);
								if(!(pst > 0) || isnan(pst))
									pst = 0.5*(ibp_pressure + jbp_pressure);
								pi_total = pst;
								hard_wall = 1;
								hard_nx = -gnx;
								hard_ny = -gny;
							} else {
							/* Ghost face in blend path: use M(n,m) pressure
							   + Monaghan AV for wall damping (same as av_mode=0).
							   Skip NS stress and HLLC — ghost stress fields are
							   not properly mirrored and HLLC sees artificial collision.
							   Guard M(n,m) stencil indices like Tier 1 path
							   (neighwork[-N] would SIGSEGV at corner faces). */
							postype pi;
							if(OrderOfAccuracy > 0 && (tmp->upperlink)->upperrelated >= 0 && tmp->lowerrelated >= 0){
								pi = VoroStressRK4_Pressure2D(
										ibp_pressure, jbp_pressure, tmp, neighwork, simpar, RT);
							} else {
								pi = 0.5*(ibp_pressure + jbp_pressure);
							}
							Voro2D_point uij;
							uij.x = jbp_vx - ibp_vx;
							uij.y = jbp_vy - ibp_vy;
							postype rvel = Vec2DDotP(&er, &uij);
							if(rvel < 0){
								postype wcomp = sqrt(ibp_rk4->w2)+sqrt(((treevorork4particletype*)jbp)->w2);
								postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
								postype drampScale = dramp/scaleFactor;
								postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
								postype meanden = 0.5*(ibp_den + jbp_den);
								postype meanCsound = 0.5*(ibp_csound + jbp_csound);
								pi = pi + (-alphavis*meanCsound*mu + betavis*mu*mu)*meanden;
							}
							pi_total = pi;
							}

						} else if(av_mode == 3) {
							/* ========== DEPRECATED: Pure HLLC (lab frame) ==========
							 * WARNING (Revision 4, expert review):
							 *   This mode is mathematically guaranteed to fail on
							 *   Lagrangian Voronoi/Laguerre meshes in flows with
							 *   contact discontinuities (e.g. KH, RT). The contact
							 *   wave is a linearly degenerate characteristic, so a
							 *   Riemann solver alone carries zero entropy flux. In
							 *   an Eulerian code the upwind advection term provides
							 *   implicit numerical dissipation, but Lagrangian cells
							 *   move with the fluid and have no advective term.
							 *   Consequence: grid-scale noise at contacts grows
							 *   unbounded → dt collapse (confirmed by KH Step 4/5).
							 *   Proof: Toro 2009 §10.2 (HLLC contact wave), LeVeque
							 *   2002 §9.5 (Godunov on linearly degenerate fields),
							 *   Springel 2010 §32 (Arepo face rest-frame motivation).
							 * USE av_mode=5 INSTEAD (face-rest-frame HLLC + mesh
							 * regularization, which is the proven Arepo recipe).
							 * No M(n,m), no NS stress, no CD10 blending.
							 * HLLC Riemann solver is the sole dissipation mechanism. */
							postype ds_mag_inv = 1.0/(facearea + 1e-30);
							postype nx_hat = dS.x * ds_mag_inv;
							postype ny_hat = dS.y * ds_mag_inv;
							postype vnL = ibp_vx*nx_hat + ibp_vy*ny_hat;
							postype vnR = jbp_vx*nx_hat + jbp_vy*ny_hat;
							postype pL = ibp_pressure;
							postype pR = jbp_pressure;

							/* MUSCL reconstruction at face midpoint.
							   tmp->x,tmp->y are stored RELATIVE to generator ibp
							   (Voro2D_FindVC uses Vec2DSub). */
							postype xf_rel_i = 0.5*(tmp->x + tmp2->x);
							postype yf_rel_i = 0.5*(tmp->y + tmp2->y);
							postype dx_ij_rel = jbp->x - ibp->x;
							postype dy_ij_rel = jbp->y - ibp->y;
							postype dx_iF = xf_rel_i;
							postype dy_iF = yf_rel_i;
							postype dx_jF = xf_rel_i - dx_ij_rel;
							postype dy_jF = yf_rel_i - dy_ij_rel;

							/* Pressure reconstruction */
							postype dp_i = ibp->stress.dPdx*dx_iF + ibp->stress.dPdy*dy_iF;
							postype dp_j = jbp->stress.dPdx*dx_jF + jbp->stress.dPdy*dy_jF;
							pL += dp_i;
							pR += dp_j;

							/* Velocity reconstruction */
							postype dvnL = (ibp->stress.gUxx*nx_hat + ibp->stress.gUxy*ny_hat)*dx_iF
							             + (ibp->stress.gUyx*nx_hat + ibp->stress.gUyy*ny_hat)*dy_iF;
							postype dvnR = (jbp->stress.gUxx*nx_hat + jbp->stress.gUxy*ny_hat)*dx_jF
							             + (jbp->stress.gUyx*nx_hat + jbp->stress.gUyy*ny_hat)*dy_jF;
							vnL += dvnL;
							vnR += dvnR;

							/* Slope limiter: clamp to prevent new extrema */
							postype pmin = fmin(ibp_pressure, jbp_pressure);
							postype pmax = fmax(ibp_pressure, jbp_pressure);
							if(pL < pmin) pL = pmin; if(pL > pmax) pL = pmax;
							if(pR < pmin) pR = pmin; if(pR > pmax) pR = pmax;
							postype vnmin = fmin(vnL - dvnL, vnR - dvnR);
							postype vnmax = fmax(vnL - dvnL, vnR - dvnR);
							if(vnL < vnmin) vnL = vnmin; if(vnL > vnmax) vnL = vnmax;
							if(vnR < vnmin) vnR = vnmin; if(vnR > vnmax) vnR = vnmax;

							/* Positivity: floor on reconstructed pressure */
							if(pL < 1e-10) pL = 1e-10;
							if(pR < 1e-10) pR = 1e-10;

							postype pst, vnst;
							hllc_face_2d(ibp_den, pL, vnL, ibp_csound,
							             jbp_den, pR, vnR, jbp_csound,
							             Gamma, &pst, &vnst);
							pi_total = pst;

							/* CD10 viscous pressure (compression only) */
							if(cd_amax > 0){
								postype dvn_hllc = vnR - vnL;
								if(dvn_hllc < 0){
									postype alpha_face = 0.5*(ibp->stress.alpha_cd + jbp->stress.alpha_cd);
									postype rho_mean = 0.5*(ibp_den + jbp_den);
									postype vsig_cd = ibp_csound + jbp_csound - fmin(0.0, dvn_hllc);
									pi_total += 0.5 * alpha_face * vsig_cd * rho_mean * (-dvn_hllc);
								}
							}

							/* Optional Monaghan AV for contact noise control */
							if(alphavis > 0){
								Voro2D_point uij;
								uij.x = jbp_vx - ibp_vx;
								uij.y = jbp_vy - ibp_vy;
								postype rvel = Vec2DDotP(&er, &uij);
								if(rvel < 0){
									postype wcomp = sqrt(ibp_rk4->w2)+sqrt(((treevorork4particletype*)jbp)->w2);
									postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
									postype drampScale = dramp/scaleFactor;
									postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
									postype meanden = 0.5*(ibp_den + jbp_den);
									postype meanCsound = 0.5*(ibp_csound + jbp_csound);
									pi_total += (-alphavis*meanCsound*mu + betavis*mu*mu)*meanden;
								}
							}
							/* tau_dot_dS_x/y remain 0 — no NS stress */

						} else if(av_mode == 5) {
							/* ========== AREPO-LAGUERRE: face rest frame HLLC + MUSCL ========== */
							/* Pure HLLC on every (real-real) face, solved in the
							   face rest frame.  MUSCL reconstruction of P and
							   v_n using cell-averaged gradients from
							   updateDenW2Pressure2DBlend, with a pair-wise
							   clamp limiter (prevents new extrema between i and
							   j).  Pressure floor for positivity.  No M(n,m)
							   blending, no NS stress, no explicit AV — the face
							   rest frame boost is what makes contact
							   discontinuities survive without the "fake
							   compression" artefact of lab-frame Godunov.

							   E-C1 fix: face velocity is taken from
							   get2dUpqradRk4, which is the same Laguerre-aware
							   (wfrac + AA-corrected) value used by the energy
							   path below.  This keeps momentum and internal
							   energy updates consistent with each other on
							   Laguerre meshes (w2_i ≠ w2_j). */
							postype ds_mag_inv = 1.0/(facearea + 1e-30);
							postype nx_hat = dS.x * ds_mag_inv;
							postype ny_hat = dS.y * ds_mag_inv;

							/* Face velocity in lab frame: v_face = v_i + uradix_ui
							   with uradix_ui = (v_face - v_i) from get2dUpqradRk4. */
							Voro2D_point uradix_ui_boost =
								gfs_upqrad_rk4(ibp_rk4,
									(treevorork4particletype*)jbp, dtold);
							voronoi_face_rotation(&uradix_ui_boost,
									(postype)0.5*(tmp->x + tmp2->x),
									(postype)0.5*(tmp->y + tmp2->y),
									ibp->x, ibp->y, jbp->x, jbp->y,
									ibp_vx, ibp_vy, jbp_vx, jbp_vy,
									er.x, er.y, dramp,
									ibp_rk4->w2,
									((treevorork4particletype*)jbp)->w2, lag_rot);
							postype wx = ibp_vx + uradix_ui_boost.x;
							postype wy = ibp_vy + uradix_ui_boost.y;
							postype wn = wx*nx_hat + wy*ny_hat;

							postype vnL_lab = ibp_vx*nx_hat + ibp_vy*ny_hat;
							postype vnR_lab = jbp_vx*nx_hat + jbp_vy*ny_hat;

							postype pL = ibp_pressure;
							postype pR = jbp_pressure;
							postype rhoL = ibp_den;
							postype rhoR = jbp_den;

							if(use_muscl){
								/* Springel-Arepo MUSCL: reconstruct {rho, vn, P}
								   at the face centroid using Green-Gauss
								   gradients that were already scaled by the
								   per-cell Barth-Jespersen/Springel TVD limiter
								   in updateDenW2Pressure2DBlend.  NOTE: Voronoi
								   corners tmp->x,tmp->y are stored in LOCAL
								   coordinates relative to the generator ibp
								   (see Voro2D_FindVC which calls Vec2DSub).
								   So xf is already (face - ibp), and the
								   face-relative-to-j is xf - (jbp-ibp). */
								postype xf_rel_i = 0.5*(tmp->x + tmp2->x);
								postype yf_rel_i = 0.5*(tmp->y + tmp2->y);
								postype dx_ij_rel = jbp->x - ibp->x;
								postype dy_ij_rel = jbp->y - ibp->y;
								postype dx_iF = xf_rel_i;
								postype dy_iF = yf_rel_i;
								postype dx_jF = xf_rel_i - dx_ij_rel;
								postype dy_jF = yf_rel_i - dy_ij_rel;

								postype drho_i = ibp->stress.dRhodx*dx_iF + ibp->stress.dRhody*dy_iF;
								postype drho_j = jbp->stress.dRhodx*dx_jF + jbp->stress.dRhody*dy_jF;
								postype dp_i = ibp->stress.dPdx*dx_iF + ibp->stress.dPdy*dy_iF;
								postype dp_j = jbp->stress.dPdx*dx_jF + jbp->stress.dPdy*dy_jF;
								postype dvxL = ibp->stress.gUxx*dx_iF + ibp->stress.gUxy*dy_iF;
								postype dvyL = ibp->stress.gUyx*dx_iF + ibp->stress.gUyy*dy_iF;
								postype dvnL0 = nx_hat*dvxL + ny_hat*dvyL;
								postype dvxR = jbp->stress.gUxx*dx_jF + jbp->stress.gUxy*dy_jF;
								postype dvyR = jbp->stress.gUyx*dx_jF + jbp->stress.gUyy*dy_jF;
								postype dvnR0 = nx_hat*dvxR + ny_hat*dvyR;

								rhoL += drho_i;
								rhoR += drho_j;
								pL += dp_i;
								pR += dp_j;
								vnL_lab += dvnL0;
								vnR_lab += dvnR0;
							}

							/* Positivity floor */
							if(pL < 1e-10) pL = 1e-10;
							if(pR < 1e-10) pR = 1e-10;
							if(rhoL < 1e-10) rhoL = 1e-10;
							if(rhoR < 1e-10) rhoR = 1e-10;

							/* Face rest frame HLLC */
							postype pst, vnst_lab;
							hllc_face_2d_rest_frame(rhoL, pL, vnL_lab, ibp_csound,
							                        rhoR, pR, vnR_lab, jbp_csound,
							                        wn, Gamma, &pst, &vnst_lab);
							pi_total = pst;
							/* Extreme faces use one HLL state built from the
							 * cell-centered pair along i→j. MUSCL values differ
							 * on the two ends of the same face, so one end was
							 * taking the shock speed and the other the
							 * geometric speed. The pair then does not cancel
							 * and the blast creates energy. */
							if(sedov_phase1_on() && dramp > 0){
								postype pmin_c = fmin(ibp_pressure, jbp_pressure);
								postype pmax_c = fmax(ibp_pressure, jbp_pressure);
								int face_extreme = (pmax_c > (postype)100.0 * fmax(pmin_c, (postype)1.0e-30));
								if(face_extreme){
									postype ps, vns;
									hll_star_state(ibp_den, ibp_pressure,
										ibp_vx*er.x + ibp_vy*er.y, ibp_csound,
										jbp_den, jbp_pressure,
										jbp_vx*er.x + jbp_vy*er.y, jbp_csound,
										Gamma, &ps, &vns);
									pi_total = ps;
									riemann_vstar = 1;
									riemann_vn = vns;
									riemann_nx = er.x;
									riemann_ny = er.y;
								}
							}

							/* Optional Monaghan AV for grid-scale noise control
							   (uses GAS_AlphaVis; disabled when alphavis==0).
							   Applied only on compression to damp cell jitter. */
							if(alphavis > 0){
								Voro2D_point uij;
								uij.x = jbp_vx - ibp_vx;
								uij.y = jbp_vy - ibp_vy;
								postype rvel = Vec2DDotP(&er, &uij);
								if(rvel < 0){
									postype wcomp = sqrt(ibp_rk4->w2)+sqrt(((treevorork4particletype*)jbp)->w2);
									postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
									postype drampScale = dramp/scaleFactor;
									postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
									postype meanden = 0.5*(ibp_den + jbp_den);
									postype meanCsound = 0.5*(ibp_csound + jbp_csound);
									pi_total += (-alphavis*meanCsound*mu + betavis*mu*mu)*meanden;
								}
							}
							/* tau_dot_dS_x/y remain 0 — no NS stress */

						} else {
							/* Two-tier blended path (real-real faces only) */
							postype OoA = OrderOfAccuracy;

							if(do_face_dbg){
#pragma omp critical (face_dbg)
								{
									int ulr = tmp->upperlink ? tmp->upperlink->upperrelated : -999;
									int llr = tmp->lowerrelated;
									void *bp_u = (ulr >= 0 && ulr < nneigh) ? neighwork[ulr].bp : (void*)0xbaadf00d;
									void *bp_l = (llr >= 0 && llr < nneigh) ? neighwork[llr].bp : (void*)0xbaadf00d;
									fprintf(stderr,"[FACE] r%d call=%d corner=%d pre-Mnm OoA=%g ulink=%p ulr=%d llr=%d nneigh=%d bp_u=%p bp_l=%p\n",
										MYID(simpar), s_force_call, corner_n, (double)OoA,
										(void*)tmp->upperlink, ulr, llr, nneigh, bp_u, bp_l);
									fflush(stderr);
								}
							}

							/* === Tier 1: M(n,m) pressure + NS stress ===
							 * BUG FIX (May 2026, Sedov2D step08_K diag):
							 * VoroStressRK4_Pressure2D macro dereferences
							 *   neighwork[tmp->upperlink->upperrelated].bp
							 *   neighwork[tmp->lowerrelated].bp
							 * unconditionally.  When either index is < 0
							 * (no stencil neighbor at corner faces),
							 * neighwork[-4] underflows and SIGSEGVs.
							 * Guard like the tau stencil at the next block:
							 * fall back to simple average. */
							postype p_mnm;
							if(OoA > 0 && (tmp->upperlink)->upperrelated >= 0 && tmp->lowerrelated >= 0){
								p_mnm = VoroStressRK4_Pressure2D(
										ibp_pressure, jbp_pressure, tmp, neighwork, simpar, RT);
							} else {
								p_mnm = 0.5*(ibp_pressure + jbp_pressure);
							}

							if(do_face_dbg){
#pragma omp critical (face_dbg)
								{ fprintf(stderr,"[FACE] r%d call=%d corner=%d post-Mnm p_mnm=%g\n",
									MYID(simpar), s_force_call, corner_n, (double)p_mnm); fflush(stderr); }
							}

							/* Viscous traction vector: τ·dS (full tensor, not just normal projection) */
							tau_dot_dS_x = 0; tau_dot_dS_y = 0;
							if(av_mode == 1 || (av_mode == 0 && nu_phys > 0)){
								/* M(n,m) face-average of τ components */
								postype txx_face, txy_face, tyy_face;
								if(OoA > 0 && (tmp->upperlink)->upperrelated >= 0 && tmp->lowerrelated >= 0){
									txx_face = VoroStressRK4_Scalar2D(
										ibp->stress.tauxx, jbp->stress.tauxx, tmp, neighwork, simpar, RT, stress.tauxx);
									txy_face = VoroStressRK4_Scalar2D(
										ibp->stress.tauxy, jbp->stress.tauxy, tmp, neighwork, simpar, RT, stress.tauxy);
									tyy_face = VoroStressRK4_Scalar2D(
										ibp->stress.tauyy, jbp->stress.tauyy, tmp, neighwork, simpar, RT, stress.tauyy);
								} else {
									txx_face = 0.5*(ibp->stress.tauxx + jbp->stress.tauxx);
									txy_face = 0.5*(ibp->stress.tauxy + jbp->stress.tauxy);
									tyy_face = 0.5*(ibp->stress.tauyy + jbp->stress.tauyy);
								}
								/* Viscous traction: τ_code = -τ_NS, so
								   τ_NS·dS = -(τ_code·dS).  Negate here so that
								   subsequent "+tau_dot_dS" gives correct
								   +τ_NS·dS direction (viscosity damps shear). */
								tau_dot_dS_x = -(txx_face * dS.x + txy_face * dS.y);
								tau_dot_dS_y = -(txy_face * dS.x + tyy_face * dS.y);
							}

							if(av_mode == 0 || av_mode == 1){
								/* M(n,m) pressure + NS stress + optional Monaghan AV
								 * Balsara (1995) switch suppresses Monaghan AV in shear-dominated
								 * regions: f = |divv| / (|divv| + |curlv| + xi). Without it,
								 * Monaghan damps rotation (KH rolls) as well as compressive noise. */
								pi_total = p_mnm;
								if(alphavis > 0){
									Voro2D_point uij;
									uij.x = jbp_vx - ibp_vx;
									uij.y = jbp_vy - ibp_vy;
									postype rvel = Vec2DDotP(&er, &uij);
									if(rvel < 0){
										postype wcomp = sqrt(ibp_rk4->w2)+sqrt(((treevorork4particletype*)jbp)->w2);
										postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
										postype drampScale = dramp/scaleFactor;
										postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
										postype meanden = 0.5*(ibp_den + jbp_den);
										postype meanCsound = 0.5*(ibp_csound + jbp_csound);
										postype divv_i  = ibp->stress.divv;
										postype curlv_i = ibp->stress.gUyx - ibp->stress.gUxy;
										postype divv_j  = jbp->stress.divv;
										postype curlv_j = jbp->stress.gUyx - jbp->stress.gUxy;
										postype xi_b    = 1.0e-4 * meanCsound / dramp;
										postype f_i = fabs(divv_i) / (fabs(divv_i) + fabs(curlv_i) + xi_b);
										postype f_j = fabs(divv_j) / (fabs(divv_j) + fabs(curlv_j) + xi_b);
										postype f_balsara = 0.5*(f_i + f_j);
										postype mon_av_pi = f_balsara * (-alphavis*meanCsound*mu + betavis*mu*mu)*meanden;
										pi_total += mon_av_pi;
										if(mon_av_pi > 0) p_av_for_heat += mon_av_pi;
									}
								}
								/* CD10 viscous pressure (Cullen-Dehnen 2010) — mirror
								 * of av_mode=3 path. Strong-shock detector that
								 * survives Voronoi cell collapse: alpha_cd→1 forces
								 * extra dissipation regardless of w2 size. */
								if(av_mode == 1 && cd_amax > 0){
									Voro2D_point uij_cd;
									uij_cd.x = jbp_vx - ibp_vx;
									uij_cd.y = jbp_vy - ibp_vy;
									postype rvel_cd = Vec2DDotP(&er, &uij_cd);
									if(rvel_cd < 0){
										postype alpha_face = 0.5*(ibp->stress.alpha_cd + jbp->stress.alpha_cd);
										postype rho_mean   = 0.5*(ibp_den + jbp_den);
										postype vsig_cd    = ibp_csound + jbp_csound - rvel_cd;
										postype cd10_pi = 0.5 * alpha_face * vsig_cd * rho_mean * (-rvel_cd);
										pi_total += cd10_pi;
										p_av_for_heat += cd10_pi;
									}
								}
								/* tau_dot_dS already computed above */
							} else {
								/* === av_mode == 2: Two-tier blend ===
								 * Revision 4 (expert review):
								 *   FIX1: use hllc_face_2d_rest_frame (Springel 2010 §32).
								 *         Lab-frame HLLC at Lagrangian contacts gives ~zero
								 *         dissipation and produces surface-tension artifacts.
								 *   FIX2: gate CD10 viscous pressure when f_pq > 0.5
								 *         (HLLC alone provides dissipation; avoid double
                                 *         dissipation positive feedback).
								 *   FIX3: contact-aware MUSCL — skip velocity reconstruction
								 *         when density jump > 10% but pressure continuous
								 *         (< 2%). Shear gradients at smooth contacts otherwise
								 *         create spurious relative v_n for HLLC to dissipate.
								 */

								/* Blending factor: symmetric f_pq = f_qp */
								postype alpha_max_pq = fmax(ibp->stress.alpha_cd, jbp->stress.alpha_cd);
								postype theta_pq = 0;
								if(ibp->stress.divv < -1e-10 || jbp->stress.divv < -1e-10)
									theta_pq = blend_theta;
								postype f_pq = fmin(1.0, alpha_max_pq/(cd_amax + 1e-30) + theta_pq);

								postype p_hllc = p_mnm;  /* fallback */
								postype Pi_cd10 = 0;

								if(f_pq > 1e-6){
									/* HLLC path */
									postype vnL, vnR, pL, pR, rhoL, rhoR, cL, cR;

									/* Project velocities onto face normal */
									postype ds_mag_inv = 1.0/(facearea + 1e-30);
									postype nx_hat = dS.x * ds_mag_inv;
									postype ny_hat = dS.y * ds_mag_inv;
									vnL = ibp_vx*nx_hat + ibp_vy*ny_hat;
									vnR = jbp_vx*nx_hat + jbp_vy*ny_hat;

									/* FIX3: detect pure contact (ρ jump, P continuous).
									 *       At such faces, velocity MUSCL must be
									 *       suppressed to avoid spurious dvn from
									 *       transverse shear gradient. */
									postype rho_mean_det = 0.5*(ibp_den + jbp_den);
									postype p_mean_det   = 0.5*(ibp_pressure + jbp_pressure);
									postype drho_rel = fabs(ibp_den - jbp_den) /
									                   (rho_mean_det + 1e-30);
									postype dp_rel   = fabs(ibp_pressure - jbp_pressure) /
									                   (p_mean_det + 1e-30);
									#define CONTACT_DRHO_THRESH 0.1
									#define CONTACT_DP_THRESH   0.02
									int is_pure_contact = (drho_rel > CONTACT_DRHO_THRESH) && (dp_rel < CONTACT_DP_THRESH);

									if(use_muscl){
										/* MUSCL reconstruction using cell-averaged gradients.
										 * ∇P, ∇v computed via Green-Gauss in updateDenW2Pressure2DBlend.
										 * Reconstruct at face midpoint: Q_L = Q̄_i + ⟨∇Q⟩_i · (x_f - x_i).
										 * tmp->x,tmp->y are stored RELATIVE to generator ibp
										 * (Voro2D_FindVC uses Vec2DSub). */
										postype xf_rel_i = 0.5*(tmp->x + tmp2->x);
										postype yf_rel_i = 0.5*(tmp->y + tmp2->y);
										postype dx_ij_rel = jbp->x - ibp->x;
										postype dy_ij_rel = jbp->y - ibp->y;

										/* Displacement: cell center → face midpoint */
										postype dx_iF = xf_rel_i;
										postype dy_iF = yf_rel_i;
										postype dx_jF = xf_rel_i - dx_ij_rel;
										postype dy_jF = yf_rel_i - dy_ij_rel;

										/* Pressure reconstruction */
										postype dp_i = ibp->stress.dPdx*dx_iF + ibp->stress.dPdy*dy_iF;
										postype dp_j = jbp->stress.dPdx*dx_jF + jbp->stress.dPdy*dy_jF;
										pL = ibp_pressure + dp_i;
										pR = jbp_pressure + dp_j;

										/* Velocity reconstruction (project gradient onto face normal).
										 * FIX3: skip at pure contacts — shear gradient
										 * ∇v is nonzero even with v·n̂ = 0, which fabricates
										 * relative v_n that HLLC would then dissipate. */
										postype dvnL = 0, dvnR = 0;
										if(!is_pure_contact){
											dvnL = (ibp->stress.gUxx*nx_hat + ibp->stress.gUxy*ny_hat)*dx_iF
											     + (ibp->stress.gUyx*nx_hat + ibp->stress.gUyy*ny_hat)*dy_iF;
											dvnR = (jbp->stress.gUxx*nx_hat + jbp->stress.gUxy*ny_hat)*dx_jF
											     + (jbp->stress.gUyx*nx_hat + jbp->stress.gUyy*ny_hat)*dy_jF;
											vnL += dvnL;
											vnR += dvnR;
										}

										/* Simple limiter: clamp to prevent new extrema */
										postype pmin = fmin(ibp_pressure, jbp_pressure);
										postype pmax = fmax(ibp_pressure, jbp_pressure);
										if(pL < pmin) pL = pmin; if(pL > pmax) pL = pmax;
										if(pR < pmin) pR = pmin; if(pR > pmax) pR = pmax;
										postype vnmin = fmin(vnL - dvnL, vnR - dvnR);
										postype vnmax = fmax(vnL - dvnL, vnR - dvnR);
										if(vnL < vnmin) vnL = vnmin; if(vnL > vnmax) vnL = vnmax;
										if(vnR < vnmin) vnR = vnmin; if(vnR > vnmax) vnR = vnmax;
									}

									pL = use_muscl ? pL : ibp_pressure;
									pR = use_muscl ? pR : jbp_pressure;
									rhoL = ibp_den;
									rhoR = jbp_den;
									cL = ibp_csound;
									cR = jbp_csound;

									/* FIX1: Face rest frame HLLC (Arepo-style).
									 *       w_n = ((v_i + v_j)/2) · n̂ boosts the Riemann
									 *       problem into the face's rest frame, where
									 *       contact discontinuities show proper relative
									 *       velocity. Unboost pstar (invariant) and
									 *       vnstar (lab = rest + w_n). */
									postype wx = 0.5*(ibp_vx + jbp_vx);
									postype wy = 0.5*(ibp_vy + jbp_vy);
									postype wn = wx*nx_hat + wy*ny_hat;

									postype pst, vnst_lab;
									hllc_face_2d_rest_frame(rhoL, pL, vnL, cL,
									                        rhoR, pR, vnR, cR,
									                        wn, Gamma,
									                        &pst, &vnst_lab);
									p_hllc = pst;

									/* FIX2: CD10 viscous pressure is active ONLY when
									 * HLLC weight is low (f_pq <= 0.5). When HLLC
									 * dominates the face it provides its own
									 * dissipation; stacking CD10 on top causes
									 * double heating → dt collapse positive feedback. */
									if(f_pq <= 0.5){
										postype dvn = vnR - vnL;
										if(dvn < 0){ /* approaching (in face rest frame same sign) */
											postype alpha_face = 0.5*(ibp->stress.alpha_cd + jbp->stress.alpha_cd);
											postype rho_mean = 0.5*(rhoL + rhoR);
											postype vsig = cL + cR - fmin(0.0, dvn);
											Pi_cd10 = 0.5 * alpha_face * vsig * rho_mean * (-dvn);
										}
									}
								}

								/* Blend: pressure is blended, NS traction scaled by (1-f) */
								pi_total = (1.0-f_pq)*p_mnm + f_pq*(p_hllc + Pi_cd10);
								tau_dot_dS_x *= (1.0-f_pq);
								tau_dot_dS_y *= (1.0-f_pq);
								/* Fix B: extract dissipative AV part — HLLC star excess + CD10.
								 *   p_hllc - p_mnm  is the Riemann jump dissipation
								 *   (Toro 2009 §10.5).  Clamped at 0 so rarefaction
								 *   stars (p_hllc < p_mnm) don't subtract — entropy
								 *   non-decrease is enforced at the source. */
								postype Pi_hllc_extra = (p_hllc > p_mnm ? (p_hllc - p_mnm) : 0);
								p_av_for_heat = f_pq * (Pi_hllc_extra + Pi_cd10);
							}
						}

						/* === Accumulate forces and energy rates === */
						/* Internal energy: reversible PdV + AV heating + NS viscous + heat conduction.
						 *
						 * Fix A+B redesign (entropy non-decrease + energy conservation joint):
						 *   pi_total = p_rev + p_av_for_heat   (decomposition)
						 *     p_rev          := p_mnm    (face-symmetric, reversible)
						 *     p_av_for_heat  := Monaghan AV + CD10 + HLLC-jump-excess   (dissipative)
						 *
						 *   FACE GATE: if u_n_compress > 0 (approaching cells):
						 *     - F_AV acts (pi_total includes p_av_for_heat) → KE drains
						 *     - ε_AV_face = p_av · u_n · |dS|  (≥0 by gate)
						 *     - die_AV_i += ½·ε_AV   (pair-symmetric: j gets the other ½ in its loop)
						 *     - dK_diss += ½·ε_AV    (AV → K via dissipative channel)
						 *   else (expansion / p_av≤0):
						 *     - pi_total reverted to p_rev only (F_AV gated off)
						 *     - ε_AV = 0
						 *   This jointly satisfies pair-energy conservation AND per-face entropy non-decrease.
						 *
						 *   Reversible PdV (-p_rev · u_rad · dS):
						 *     - enters die (em=0 ie integration)
						 *     - does NOT enter dK_diss (K invariant under adiabatic PdV;
						 *       Springel & Hernquist 2002 MNRAS 333, 649)
						 *
						 *   NS viscous stress (face-pair exact, τ·dS·u_rad):
						 *     - enters both die and dK_diss
						 *     - per-cell sum ≥ 0 in well-resolved limit (τ:∇v ≥ 0)
						 *     - per-face can be either sign; cell-level clamp applied after loop.
						 */
						Voro2D_point uradix_ui = gfs_upqrad_rk4(ibp_rk4, (treevorork4particletype*)jbp, dtold);
						voronoi_face_rotation(&uradix_ui,
								(postype)0.5*(tmp->x + tmp2->x),
								(postype)0.5*(tmp->y + tmp2->y),
								ibp->x, ibp->y, jbp->x, jbp->y,
								ibp_vx, ibp_vy, jbp_vx, jbp_vy,
								er.x, er.y, dramp,
								ibp_rk4->w2,
								((treevorork4particletype*)jbp)->w2, lag_rot);
						/* Stationary hard wall: the face velocity has no normal part. */
						if(hard_wall){
							postype vn_i = ibp_vx*hard_nx + ibp_vy*hard_ny;
							postype urn = uradix_ui.x*hard_nx + uradix_ui.y*hard_ny;
							postype corr = urn + vn_i;
							uradix_ui.x -= corr*hard_nx;
							uradix_ui.y -= corr*hard_ny;
						}

						/* Cell-centered HLL. With MUSCL on, av_mode 5 already built
						 * P* from limited face states; do not overwrite it.
						 * Ghost faces stay on the wall path. */
						if(sedov_phase1_on() && !use_muscl && !jbp_is_ghost && facearea > 0){
							postype ps, vns;
							postype invA = (postype)1.0 / facearea;
							postype nx = dS.x * invA;
							postype ny = dS.y * invA;
							p_av_for_heat = 0;
							tau_dot_dS_x = 0;
							tau_dot_dS_y = 0;
							hll_star_state(ibp_den, ibp_pressure, ibp_vx*nx + ibp_vy*ny, ibp_csound,
									jbp_den, jbp_pressure, jbp_vx*nx + jbp_vy*ny, jbp_csound,
									Gamma, &ps, &vns);
							pi_total = ps;
							phase1_extreme = 1;
							phase1_vn = vns;
							phase1_nx = nx;
							phase1_ny = ny;
						}

						/* Compression gate on (v_i - v_j)·n̂.  er already points i→j. */
						/* Restoring pressure along this face. Zero at and above the
						 * local cutoff, and still present when Δv = 0. It is
						 * part of pi_total, so the pair work stays in dE. */
						if(!jbp_is_ghost){
							postype vol_j = ((treevorork4particletype*)jbp)->volume;
							double vclose = -((jbp_vx - ibp_vx)*er.x + (jbp_vy - ibp_vy)*er.y);
							if(vclose < 0) vclose = 0;
							double qpair = (jbp_vx - ibp_vx)*er.x
									+ (jbp_vy - ibp_vy)*er.y;
							postype p_pair = (postype)gfs_pair_pressure(
									(double)dramp,
									(double)ibp_rk4->volume, (double)vol_j,
									(double)ibp_den, (double)jbp_den,
									(double)ibp_csound, (double)jbp_csound,
									vclose);
							p_pair = (postype)gfs_pair_work_limit(
									(double)p_pair, (double)facearea,
									(double)GAS_dtold(simpar),
									(double)ibp->mass, (double)jbp->mass,
									qpair,
									(double)ibp->ie, (double)jbp->ie, 6.0);
							/* Charge cap: s_i from the face velocity this end
							 * will use for the work (ua below), s_j = qA - s_i. */
							if(p_pair > 0){
								double uax, uay;
								if(phase1_extreme && !geom_fv){
									uax = phase1_vn*phase1_nx; uay = phase1_vn*phase1_ny;
								} else if(riemann_vstar && !geom_fv){
									uax = riemann_vn*riemann_nx; uay = riemann_vn*riemann_ny;
								} else {
									uax = ibp_vx + uradix_ui.x; uay = ibp_vy + uradix_ui.y;
								}
								double s_i = (uax - ibp_vx)*dS.x + (uay - ibp_vy)*dS.y;
								double qA  = (jbp_vx - ibp_vx)*dS.x + (jbp_vy - ibp_vy)*dS.y;
								{
								postype pp0 = p_pair;
								p_pair = (postype)gfs_pair_charge_limit(
										(double)p_pair, s_i, qA - s_i,
										(double)GAS_dtold(simpar),
										(double)ibp->ie, (double)jbp->ie, 6.0);
								if(p_pair < pp0) faud_flags |= 8;
								}
							}
							if(p_pair > 0){
								pi_total += p_pair;
								faud_flags |= 4;
#ifdef _OPENMP
#pragma omp atomic
#endif
								gfs_pair_face_ends++;
							}
						}

						/* GFS_FACE_CHARGE_LIMIT (default off). */
						if(gfs_face_charge_on() && !jbp_is_ghost && pi_total > 0){
							double uax, uay;
							if(phase1_extreme && !geom_fv){
								uax = phase1_vn*phase1_nx; uay = phase1_vn*phase1_ny;
							} else if(riemann_vstar && !geom_fv){
								uax = riemann_vn*riemann_nx; uay = riemann_vn*riemann_ny;
							} else {
								uax = ibp_vx + uradix_ui.x; uay = ibp_vy + uradix_ui.y;
							}
							double s_i = (uax - ibp_vx)*dS.x + (uay - ibp_vy)*dS.y;
							double qA  = (jbp_vx - ibp_vx)*dS.x + (jbp_vy - ibp_vy)*dS.y;
							double pc = gfs_pair_charge_limit((double)pi_total, s_i, qA - s_i,
									(double)GAS_dtold(simpar),
									(double)ibp->ie, (double)jbp->ie, 6.0);
							if(pc < (double)pi_total){
								double f = pc / (double)pi_total;
								faud_flags |= 16;
								p_av_for_heat *= f;
								pi_total = (postype)pc;
							}
						}

						postype u_n_compress;
						{
							Voro2D_point dv_av;
							dv_av.x = jbp_vx - ibp_vx;
							dv_av.y = jbp_vy - ibp_vy;
							u_n_compress = -Vec2DDotP(&dv_av, &er);
						}

						/* Apply AV gate: when not compressing, strip p_av_for_heat from pi_total.
						 * This is the key change that makes BOTH energy and entropy hold. */
						postype eps_av_face = 0;
						if(p_av_for_heat > 0 && u_n_compress > 0){
							eps_av_face = p_av_for_heat * u_n_compress * facearea;
						} else if(p_av_for_heat != 0){
							pi_total -= p_av_for_heat;   /* gate dissipative force off */
							p_av_for_heat = 0;
						}

						/* Reversible PdV from face-symmetric reference pressure.
						 *   p_rev_face = pi_total - p_av_for_heat
						 * In av_mode==0/1/2:  p_rev_face = p_mnm (M(n,m) symmetric centered avg)
						 * In av_mode==3/5/ghost:  p_av_for_heat=0 → p_rev_face = pi_total
						 *   (preserves OLD behavior for those paths)
						 * This term does NOT touch dK_diss (Springel & Hernquist 2002). */
						{
							postype p_rev_face = pi_total - p_av_for_heat;
							postype die_rev_face = -p_rev_face * Vec2DDotP(&uradix_ui, &dS);
							die += die_rev_face;
							(void)dK_pdv_factor;  /* deprecated knob — superseded by ε_AV routing */
						}
						/* Pair-symmetric AV heating (½ here, ½ in j's loop) — ≥0 by construction */
						if(eps_av_face > 0){
							postype half_eps = 0.5 * eps_av_face;
							die     += half_eps;
							dK_diss += half_eps;
						}
						/* NS viscous heating: face-pair exact */
						{
							postype die_visc_face = tau_dot_dS_x * uradix_ui.x + tau_dot_dS_y * uradix_ui.y;
							die     += die_visc_face;
							dK_diss += die_visc_face;
						}

						/* Heat conduction: Q = χ ρ_face (Tj-Ti)/d_ij * facearea — dissipative.
						 * dramp is floored at heff (= cell radius) — same floor used by CFL —
						 * to avoid divide-by-near-zero when Voronoi tessellation produces
						 * degenerate face geometry (closely-spaced generators / S-H clipping
						 * residual / ring-IC ring-boundary near-duplicate). Without this,
						 * a single bad face can inflate dK_diss by ~10²⁰ and blow up K. */
						if(nu_phys > 0 && prandtl > 0 && !jbp_is_ghost && !sedov_phase1_on()){
							postype chi = nu_phys / prandtl;
							postype Ti = ibp_pressure / ibp_den;
							postype Tj = jbp_pressure / jbp_den;
							postype rho_face = 0.5*(ibp_den + jbp_den);
							postype dramp_cond = fmax(dramp, 0.25*sqrt(ibp_rk4->volume));
							postype die_cond_face = chi * rho_face * (Tj - Ti) / dramp_cond * facearea;
							die += die_cond_face;
							dK_diss += die_cond_face;
						}

						/* Total energy: ua = v_face = v_i + (v_face - v_i)
						   ensures dte = die + dke consistency */
						Voro2D_point ua;
						if(phase1_extreme && !geom_fv){
							ua.x = phase1_vn * phase1_nx;
							ua.y = phase1_vn * phase1_ny;
						} else if(riemann_vstar && !geom_fv){
							ua.x = riemann_vn * riemann_nx;
							ua.y = riemann_vn * riemann_ny;
						} else {
							ua.x = ibp_vx + uradix_ui.x;
							ua.y = ibp_vy + uradix_ui.y;
						}
						dte += gfs_face_work2d(pi_total, dS.x, dS.y,
                            tau_dot_dS_x, tau_dot_dS_y, ua.x, ua.y);
						dvb += Vec2DDotP(&ua, &dS);
						if(gfs_dynw2_active && riemann_vstar && !jbp_is_ghost){
							/* realised face speed minus HLL v* (independent check) */
							double dv = (double)(ua.x*riemann_nx + ua.y*riemann_ny) - (double)riemann_vn;
#ifdef _OPENMP
#pragma omp atomic
#endif
							dyn_fchk_s2 += dv*dv;
#ifdef _OPENMP
#pragma omp atomic
#endif
							dyn_fchk_n += 1;
						}
						if(gfs_faud_on() && !jbp_is_ghost){
							size_t fs = (size_t)PINDX(ibp_rk4);
							if(fs < faud_cap){
								int fk = faud_n[fs]++;
								if(fk < FAUD_MAX){
									size_t fa = fs*FAUD_MAX + fk;
									faud_j[fa] = (long)PINDX((treevorork4particletype*)jbp);
									faud_f[fa] = -(double)pi_total * (double)Vec2DDotP(&ua, &dS);
									faud_p[fa] = (double)pi_total;
									faud_u[fa] = (double)Vec2DDotP(&ua, &dS);
									faud_fl[fa] = faud_flags | (riemann_vstar ? 1 : 0) | (phase1_extreme ? 2 : 0);
								}
							}
						}
						/* Volume swept by the Riemann contact. Interior faces cancel. */
						if(riemann_vstar && sedov_lagvol_on() && lag_sw &&
								(size_t)PINDX(ibp_rk4) < lag_vt_cap){
							lag_sw[(size_t)PINDX(ibp_rk4)] += Vec2DDotP(&ua, &dS);
						}

						/* Kinetic energy */
						Voro2D_point ub;
						ub.x = ibp_vx;
						ub.y = ibp_vy;
						dke += -pi_total * Vec2DDotP(&ub, &dS)
						     + tau_dot_dS_x * ub.x + tau_dot_dS_y * ub.y;

						/* Force: -p·dS + τ·dS */
						fx += -pi_total * dS.x + tau_dot_dS_x;
						fy += -pi_total * dS.y + tau_dot_dS_y;

						/* Signal velocity for CFL and CD10 */
						Voro2D_point dv;
						dv.x = jbp_vx - ibp_vx;
						dv.y = jbp_vy - ibp_vy;
						postype VdotR = Vec2DDotP(&dv, &er);
						postype vsig = jbp_csound + ibp_csound - MIN(0, VdotR);
						/* A flattened real cell must use its true thickness.
						 * Flooring dramp up to sqrt(volume) let a Sedov shell
						 * particle step across its neighbor. Ghost mirrors
						 * keep the floor so a particle on the wall does not
						 * drive dt to zero. */
						postype heff = 0.25*sqrt(ibp_rk4->volume);
						postype dramp_cfl = (jbp_is_ghost) ? fmax(dramp, heff) : dramp;
						postype dt = 2*Courant*dramp_cfl/vsig;

						/* dt3: 0.1 * d / |Δv|. The old 0.1*d/|Δv/2|^2 has units time^2/length. */
						postype uij_x_half = 0.5*(jbp_vx - ibp_vx);
						postype uij_y_half = 0.5*(jbp_vy - ibp_vy);
						postype uij2 = uij_x_half*uij_x_half + uij_y_half*uij_y_half;
						if(uij2 > 0){
							postype dt3 = 0.1*dramp_cfl / (2.0*sqrt(uij2));
							if(dt3 < dt) dt = dt3;
						}

						if(isnan(dt)){
							DEBUGPRINT("P%d blend: nan dt %d p%ld xy= %g %g : j=%ld jxy= %g %g dramp= %g vsig= %g cs_i= %g cs_j= %g pi_tot= %g\n",
									MYID(simpar), i, (long)PINDX(p+i), p[i].x, p[i].y,
									(long)PINDX((treevorork4particletype*)jbp), jbp->x, jbp->y,
									dramp, vsig, ibp_csound, jbp_csound, pi_total);
							dt = 1e-10;
						}
						if(dt < 1e-6){
							fprintf(stderr,"[HYDRO_CFL] P%d i=%d dt=%g dramp=%g dramp_cfl=%g vsig=%g csound_i=%g csound_j=%g vol=%g x=%g y=%g uij2=%g\n",
								MYID(simpar), i, dt, dramp, dramp_cfl, vsig, ibp_csound, jbp_csound, ibp_rk4->volume, ibp_rk4->x, ibp_rk4->y, uij2);
						}
						ibp_rk4->dt = MIN(ibp_rk4->dt, dt);
						if(dt < Dtime) Dtime = dt;

						/* Track vsig_max for CD10 (home cell only).
						   The face i-j also appears in j's face list where j
						   is home; by face-symmetry of vsig, j's vsig_max
						   will be set there. Writing only ibp->stress.vsig_max
						   removes the OMP critical-section hot spot. */
						if(av_mode >= 1){
							/* For ghost faces, use sound-speed-only signal velocity
							   (reversed velocity inflates the full vsig artificially) */
							postype vsig_cd = jbp_is_ghost ?
								(ibp_csound + jbp_csound) : vsig;
							if(vsig_cd > ibp->stress.vsig_max) ibp->stress.vsig_max = vsig_cd;
						}
					}
					tmp = tmp->upperlink;
				} while(tmp != vorocorner);
				if(do_i_dbg){
#pragma omp critical (i_dbg_pf)
					{ fprintf(stderr,"[FORCE_DBG] r%d ix=%d iy=%d i=%d call=%d post-face fx=%g fy=%g die=%g dKd=%g vol=%g\n", MYID(simpar), ix, iy, i, s_force_call, (double)fx, (double)fy, (double)die, (double)dK_diss, (double)ibp_rk4->volume); fflush(stderr); }
				}

				/* Viscous CFL: dt_visc = 0.5 h^2 / max(nu_phys, nu_cd, chi)
				   Evaluated once per particle (depends only on i's state). */
				if(av_mode >= 1 || nu_phys > 0){
					postype h_i = sqrt(ibp_rk4->volume);
					postype nu_cd_i = ibp->stress.alpha_cd * h_i * ibp_csound;
					postype chi = (nu_phys > 0 && prandtl > 0) ? nu_phys / prandtl : 0;
					postype nu_eff = fmax(fmax(nu_phys, nu_cd_i), chi);
					if(nu_eff > 0){
						postype dt_visc = 0.5 * h_i * h_i / nu_eff;
						if(dt_visc < 1e-6){
							fprintf(stderr,"[VISC_CFL] P%d i=%d dt_visc=%g h_i=%g nu_eff=%g alpha_cd=%g csound=%g den=%g P=%g ie=%g vol=%g x=%g y=%g\n",
								MYID(simpar), i, dt_visc, h_i, nu_eff, ibp->stress.alpha_cd, ibp_csound, ibp_den, ibp_pressure, ibp_rk4->ie, ibp_rk4->volume, ibp_rk4->x, ibp_rk4->y);
						}
						ibp_rk4->dt = MIN(ibp_rk4->dt, dt_visc);
						if(dt_visc < Dtime) Dtime = dt_visc;
					}
				}

				if(vaud_on_l && (size_t)PINDX(ibp_rk4) < vaud_cap)
					vaud_rate[(size_t)PINDX(ibp_rk4)] = dvb;
				if(sedov_phase1_on()){
					/* die holds dE/dt. The kick rebuilds ie from E − kinetic. */
					ibp_rk4->die = (postype)dte;
					ibp->stress.dK = 0;
				} else {
				ibp_rk4->die = die;
				/* Fix A: per-cell entropy gate — dK_diss must be ≥ 0.
				 * The face-pair NS viscous term Σ_faces τ·dS·(v_f-v_i) is positive
				 * in the well-resolved limit (= q_NS·V ≥ 0), but individual face
				 * terms can be negative, and discretization noise/boundary effects
				 * can drive the cell sum slightly negative.  Clamping enforces the
				 * 2nd law per cell, costing only that small noise (well below the
				 * AV heating signal). */
				if(dK_diss < 0) dK_diss = 0;
				/* Convert dissipative die to entropy rate dK/dt = (γ-1) * q_diss / ρ^γ
				 * where q_diss = dK_diss/V_cell (volumetric rate), so per cell:
				 * dK/dt = (γ-1) * dK_diss / (V_cell * ρ^γ) = (γ-1) * dK_diss / (m * ρ^(γ-1)) */
				if(!isfinite(dK_diss)){
					fprintf(stderr,"[GUARD] r%d ix=%d iy=%d i=%d call=%d dK_diss=%g (NaN/Inf) den=%g P=%g cs=%g K=%g\n",
						MYID(simpar), ix, iy, i, s_force_call, (double)dK_diss,
						(double)ibp_den, (double)ibp_pressure, (double)ibp_csound, (double)ibp->stress.K);
					fflush(stderr);
					dK_diss = 0;
				}
				if(ibp_rk4->mass > 0 && ibp_den > 0){
					postype rho_pow = pow((double)ibp_den, (double)(Gamma-1));
					ibp->stress.dK = (Gamma-1) * dK_diss / (ibp_rk4->mass * rho_pow);
					if(!isfinite(ibp->stress.dK)){
						fprintf(stderr,"[GUARD] r%d ix=%d iy=%d i=%d call=%d dK=%g (NaN/Inf) rho_pow=%g mass=%g dK_diss=%g\n",
							MYID(simpar), ix, iy, i, s_force_call, (double)ibp->stress.dK,
							(double)rho_pow, (double)ibp_rk4->mass, (double)dK_diss);
						fflush(stderr);
						ibp->stress.dK = 0;
					}
				} else {
					ibp->stress.dK = 0;
				}
				/* dK-aware CFL: dt ≤ DKCFL_FRAC · K / |dK|.
				 * Mode 2 (Sedov shock-front, P-ratio 5700:1 face) produced
				 * |dK|≈1e+9 vs K≈1450 → ΔK/K~40% in one substep. Shrinking dt
				 * preserves conservation; no direct dK clipping.
				 * K derived locally from P/ρ^γ so the constraint works in
				 * both entropy_mode=0 (ie-mode) and entropy_mode=1. */
				{
					postype dK_abs = fabs(ibp->stress.dK);
					if(dK_abs > 0 && ibp_den > 0){
						postype rho_pow_K = pow((double)fmax(ibp_den,(postype)1e-30), (double)Gamma);
						postype K_eff = ibp_pressure / rho_pow_K;
						if(K_eff < DKCFL_KFLOOR) K_eff = DKCFL_KFLOOR;
						postype dt_dK = DKCFL_FRAC * K_eff / dK_abs;
						if(dt_dK < 1e-9){
							fprintf(stderr,"[DKCFL] P%d i=%d dt_dK=%g K_eff=%g dK=%g den=%g P=%g cs=%g x=%g y=%g\n",
								MYID(simpar), i, (double)dt_dK, (double)K_eff, (double)ibp->stress.dK,
								(double)ibp_den, (double)ibp_pressure, (double)ibp_csound,
								(double)ibp_rk4->x, (double)ibp_rk4->y);
						}
						ibp_rk4->dt = MIN(ibp_rk4->dt, dt_dK);
						if(dt_dK < Dtime) Dtime = dt_dK;
					}
				}
				} /* end !sedov_phase1 dK path */
				if(do_i_dbg){
#pragma omp critical (i_dbg_pdk)
					{ fprintf(stderr,"[FORCE_DBG] r%d ix=%d iy=%d i=%d call=%d post-dK dK=%g mass=%g vol=%g\n", MYID(simpar), ix, iy, i, s_force_call, (double)ibp->stress.dK, (double)ibp_rk4->mass, (double)ibp_rk4->volume); fflush(stderr); }
				}
				ibp_rk4->ax = fx/ibp_rk4->mass;
				ibp_rk4->ay = fy/ibp_rk4->mass;

				/* Hyperviscosity force: dv/dt -= ν₄ × biharm_v_i
				 * ν₄ = α₄ × cs × Δx³, with Δx = sqrt(V_i) (cell-local scale).
				 * Selectively damps high-k modes (rate ∝ ν₄ k⁴).
				 * Optional cap: |a_HV| ≤ cap·cs²/Δx (CFL acceleration) — prevents
				 * lap_v runaway from feeding back into a destabilizing force. */
				{
					postype hyperv_alpha = GAS_HYPERVALPHA(simpar);
					if(hyperv_alpha > 0 && ibp_rk4->volume > 0){
						postype invVol_hv = 1.0/ibp_rk4->volume;
						postype dx_eff = sqrt(ibp_rk4->volume);
						postype nu4 = hyperv_alpha * ibp_csound * dx_eff*dx_eff*dx_eff;
						postype a_hv_x = -nu4 * biharm_vx_acc * invVol_hv;
						postype a_hv_y = -nu4 * biharm_vy_acc * invVol_hv;
						postype hv_cap = GAS_HYPERVFORCECAP(simpar);
						if(hv_cap > 0){
							postype a_hv_mag = sqrt(a_hv_x*a_hv_x + a_hv_y*a_hv_y);
							postype a_hv_max = hv_cap * ibp_csound * ibp_csound / dx_eff;
							if(a_hv_mag > a_hv_max && a_hv_mag > 0){
								postype s = a_hv_max / a_hv_mag;
								a_hv_x *= s; a_hv_y *= s;
							}
						}
						ibp_rk4->ax += a_hv_x;
						ibp_rk4->ay += a_hv_y;
					}
				}

				/* Acceleration CFL: dt ≤ ACC_CFL_FRAC · sqrt(h_i / |a_i|).
				 * Mode 2 (Sedov shock-front): ∇P/ρ jumps ~4 orders across an
				 * extreme-P-ratio face → |a|~1e+10 → free-fall time
				 * τ_a = sqrt(h/|a|) collapses to ns. This CFL keeps the cell
				 * from traversing more than ACC_CFL_FRAC² · h_i per substep,
				 * preventing position+velocity overshoot that the K-based CFL
				 * cannot anticipate (since K-CFL acts after-the-fact on the
				 * resulting dK). Preserves conservation. */
				{
					postype ax_i = ibp_rk4->ax;
					postype ay_i = ibp_rk4->ay;
					postype amag2 = ax_i*ax_i + ay_i*ay_i;
					if(amag2 > 0 && ibp_rk4->volume > 0){
						postype amag = sqrt(amag2);
						postype h_i = sqrt(ibp_rk4->volume);
						postype dt_acc = ACC_CFL_FRAC * sqrt(h_i / amag);
						if(dt_acc < 1e-9){
							fprintf(stderr,"[ACC_CFL] P%d i=%d dt_acc=%g |a|=%g h_i=%g x=%g y=%g den=%g P=%g\n",
								MYID(simpar), i, (double)dt_acc, (double)amag, (double)h_i,
								(double)ibp_rk4->x, (double)ibp_rk4->y,
								(double)ibp_den, (double)ibp_pressure);
						}
						ibp_rk4->dt = MIN(ibp_rk4->dt, dt_acc);
						if(dt_acc < Dtime) Dtime = dt_acc;
					}
				}

				/* Store face-averaged velocity offset for XSPH position drift.
				 * Used by integrator only when GAS_XSPHEPS > 0. */
				if(xsph_w_acc > 0){
					ibp->stress.v_smooth_x = xsph_vx_acc / xsph_w_acc;
					ibp->stress.v_smooth_y = xsph_vy_acc / xsph_w_acc;
				} else {
					ibp->stress.v_smooth_x = 0;
					ibp->stress.v_smooth_y = 0;
				}

				if(isnan(fx)){
					DEBUGPRINT("P%d blend: nan fx %d : %g %g %ld p= %g\n",
							MYID(simpar), i, ibp->x, ibp->y, PINDX(ibp), ibp_pressure);
					if(gfs_dynw2_active){ fprintf(stderr,"[DYNW2] nan fx: den=%g vol=%g w2=%g w2old=%g cs=%g dtold=%g fy=%g die=%g\n",
						(double)ibp_den,(double)ibp_rk4->volume,(double)ibp_rk4->w2,(double)ibp_rk4->w2old,(double)ibp_csound,(double)dtold,(double)fy,(double)die); fflush(stderr); }
					exit(0);
				}
				if(do_i_dbg){
#pragma omp critical (i_dbg_out)
					{ fprintf(stderr,"[FORCE_DBG] r%d ix=%d iy=%d i=%d call=%d exit fx=%g fy=%g die=%g dK_diss=%g\n",
						MYID(simpar), ix, iy, i, s_force_call, (double)fx, (double)fy, (double)die, (double)dK_diss); fflush(stderr); }
				}
				/* Adaptive expansion cleanup: free per-particle expansion buffers (if used)
				 * and restore cell-level pointers for the next i-iteration. */
				if(neighbors_e){
					free(neighbors_e); free(neighwork_e);
					neighbors = neighbors_save;
					neighwork = neighwork_save;
					nneigh = nneigh_save;
				}
			}
			free(p); free(neighbors); free(neighwork);
		}
		free(vorocorner);
		if(do_iy_dbg){
#pragma omp critical (iy_dbg_out)
			{ fprintf(stderr,"[FORCE_DBG] r%d iy=%d out call=%d\n", MYID(simpar), iy, s_force_call); fflush(stderr); }
		}
	}
	if(gfs_faud_on()) faud_match(s_force_call);
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d delta impl exit Dtime=%g call=%d\n", MYID(simpar), (double)Dtime, s_force_call); fflush(stderr); }
	return Dtime;
}

/* ================================================================
 *  getAccVoro2DBlend: Original entry point (calls _impl).
 * ================================================================ */
/* GFS_DYN_W2 (see gfs_dynw2_on): face collection, PCG solve, diagnostics. */
typedef struct { int i, j, ext; double a, b, d, dd, dW, vstar_rel; } dyn_face_t;
static dyn_face_t *dyn_f = NULL; static size_t dyn_fn = 0, dyn_fcap = 0;
/* step accumulators (sums over the 4 stages) */
static int dyn_stage_cur = 0; static double dyn_dtlim_last = 1e30;
static double dyn_r2e, dyn_b2e, dyn_r2o, dyn_b2o, dyn_dv2e, dyn_vs2e, dyn_dv2o;
static long dyn_ne, dyn_no, dyn_nbad, dyn_nbar; static int dyn_itmax; static double dyn_wratio_max;
static void dyn_step_reset(void){
	dyn_r2e = dyn_b2e = dyn_r2o = dyn_b2o = dyn_dv2e = dyn_vs2e = dyn_dv2o = 0;
	dyn_ne = dyn_no = dyn_nbad = dyn_nbar = 0; dyn_itmax = 0; dyn_wratio_max = 0;
	dyn_fchk_s2 = 0; dyn_fchk_n = 0;
}
static void dyn_face_push(dyn_face_t *buf, size_t n){
	if(dyn_fn + n > dyn_fcap){
		dyn_fcap = (dyn_fn + n)*2 + 1024;
		dyn_f = (dyn_face_t*)realloc(dyn_f, dyn_fcap*sizeof(dyn_face_t));
	}
	memcpy(dyn_f + dyn_fn, buf, n*sizeof(dyn_face_t));
	dyn_fn += n;
}
/* Returns the Dt limit from cell validity (1e30 if none). */
static double gfs_dynw2_solve(SimParameters *simpar, int stage, postype Gamma,
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *)){
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	int mx = BASICCELL_MX(simpar), my = BASICCELL_MY(simpar);
	double ratio = gfs_env_d("GFS_DYN_W2_RATIO", 100.0);
	double px = gfs_env_d("GFS_DYN_W2_PX", 100.0);
	int mid = (int)gfs_env_d("GFS_DYN_W2_MID", 0);
	double delta = gfs_env_d("GFS_DYN_W2_DELTA", 0.2);
	double tol = gfs_env_d("GFS_DYN_W2_TOL", 1e-10);
	int maxit = (int)gfs_env_d("GFS_DYN_W2_MAXIT", 2000);
	double vbw = gfs_env_d("GFS_DYN_W2_BARRIER", 1000.0);
	double tau = (double)GAS_dtold(simpar);
	int i, iy;
	size_t max_id = 0;
	for(i=0;i<nbp;i++){ size_t id = (size_t)PINDX((treevorork4particletype*)(bp+i)); if(id > max_id) max_id = id; }
	dyn_ensure(max_id);
	int *imap = (int*)malloc((max_id+1)*sizeof(int));
	for(size_t k=0;k<=max_id;k++) imap[k] = -1;
	for(i=0;i<nbp;i++) imap[(size_t)PINDX((treevorork4particletype*)(bp+i))] = i;
	dyn_fn = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if((int)gfs_env_d("GFS_DYN_W2_OMP", 0))
#endif
	for(iy=1;iy<my-1;iy++){
		int mp = 4000, ix;
		Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		size_t nb = 0, cb = 256;
		dyn_face_t *buf = (dyn_face_t*)malloc(cb*sizeof(dyn_face_t));
		for(ix=1;ix<mx-1;ix++){
			int np, nneigh, k;
			treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
			Voro2D_point *neighbors = find2DNeighboringBP(simpar,ix,iy,&nneigh);
			Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
			for(k=0;k<np;k++){
				treevorork4particletype *ib = p[k].bp;
				treevorostressrk4particletype *ibs = (treevorostressrk4particletype*)ib;
				Voro2D_point center;
				center.x = p[k].x; center.y = p[k].y;
				center.indx = PINDX(p+k); center.csound = p[k].csound; center.w2 = p[k].w2;
				Voro2D_point *nb_use = neighbors, *nw_use = neighwork, *ne = NULL, *nwe = NULL;
				int nn_use = nneigh;
				int ip = Voro2D_FindVC(&center, nb_use, nw_use, nn_use, vorocorner, mp, boxsize);
				if(Voro2D_HasUnassignedCorner(vorocorner, ip)){
					int R;
					for(R=2;R<=4;R++){
						int nne;
						if(ne){ free(ne); free(nwe); }
						ne = searchCellRk4Neighbors2D_R(simpar, ix, iy, R, &nne);
						nwe = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nne);
						ip = Voro2D_FindVC(&center, ne, nwe, nne, vorocorner, mp, boxsize);
						nb_use = ne; nw_use = nwe; nn_use = nne;
						if(!Voro2D_HasUnassignedCorner(vorocorner, ip)) break;
					}
				}
				size_t idi = (size_t)PINDX(ib);
				Voro2D_Corner *tmp = vorocorner;
				do {
					if(tmp->upperrelated >= 0 && tmp->upperrelated < nn_use && nw_use[tmp->upperrelated].bp){
						treevorork4particletype *jb = (treevorork4particletype*)nw_use[tmp->upperrelated].bp;
						treevorostressrk4particletype *jbs = (treevorostressrk4particletype*)jb;
						if(PINDX(jb) != MAX_INDEX && (size_t)PINDX(jb) > idi && (size_t)PINDX(jb) <= max_id
								&& imap[(size_t)PINDX(jb)] >= 0){
							Voro2D_Corner *tmp2 = tmp->upperlink;
							double area = Vec2DLength(tmp,tmp2);
							double rx = jb->x - ib->x, ry = jb->y - ib->y;
							double d = sqrt(rx*rx + ry*ry);
							if(d > 0 && area > 0){
								double ex = rx/d, ey = ry/d;
								double vni = ib->vx*ex + ib->vy*ey, vnj = jb->vx*ex + jb->vy*ey;
								double dd = vnj - vni, nub = 0.5*(vni + vnj);
								double dW = (double)ib->w2 - (double)jb->w2;
								Voro2D_point ur; ur.x = 0; ur.y = 0;
								voronoi_face_rotation(&ur, (postype)0.5*(tmp->x + tmp2->x), (postype)0.5*(tmp->y + tmp2->y),
									ib->x, ib->y, jb->x, jb->y, ib->vx, ib->vy, jb->vx, jb->vy,
									(postype)ex, (postype)ey, (postype)d, ib->w2, jb->w2, 1);
								double rot = ur.x*ex + ur.y*ey;
								postype ps, vns;
								hll_star_state(ibs->den, ibs->pressure, (postype)vni, ibs->csound,
									jbs->den, jbs->pressure, (postype)vnj, jbs->csound, Gamma, &ps, &vns);
								double pmn = fmin(ibs->pressure, jbs->pressure), pmxv = fmax(ibs->pressure, jbs->pressure);
								int ext = (pmxv > px*fmax(pmn, 1e-30));
								double vt = (mid && !ext) ? (nub + rot) : (double)vns;
								dyn_face_t f;
								f.i = imap[idi]; f.j = imap[(size_t)PINDX(jb)]; f.ext = ext;
								f.a = area*(ext ? ratio : 1.0);
								f.b = 2*d*(vt - nub - rot) + dW*dd/d;
								/* Validity barrier: past (1-2 delta) d^2 the target keeps
								 * dW/d^2 fixed (dW' = 2 dW ddot/d) and relaxes |dW| back over
								 * tau = dt_old, with weight a_f*vbw. Counted in [DYNW2] nbar. */
								if(vbw > 0 && fabs(dW) > (1-2*delta)*d*d && tau > 0){
									double ex_ = fabs(dW) - (1-2*delta)*d*d;
									f.b = 2*dW*dd/d - (dW > 0 ? 1 : -1)*ex_/tau;
									f.a = area*vbw*(ext ? ratio : 1.0);
									f.ext = ext | 2;
								}
								f.d = d; f.dd = dd; f.dW = dW;
								f.vstar_rel = (double)vns - nub - rot;
								if(nb == cb){ cb *= 2; buf = (dyn_face_t*)realloc(buf, cb*sizeof(dyn_face_t)); }
								buf[nb++] = f;
							}
						}
					}
					tmp = tmp->upperlink;
				} while(tmp != vorocorner);
				if(ne){ free(ne); free(nwe); }
			}
			free(p); free(neighbors); free(neighwork);
		}
#ifdef _OPENMP
#pragma omp critical (dynw2_push)
#endif
		dyn_face_push(buf, nb);
		free(buf); free(vorocorner);
	}
	/* PCG on L_a x = B^T A b */
	size_t f; int n = nbp;
	double *x = (double*)calloc(n, sizeof(double)), *g = (double*)calloc(n, sizeof(double));
	double *r = (double*)malloc(n*sizeof(double)), *z = (double*)malloc(n*sizeof(double));
	double *pp = (double*)malloc(n*sizeof(double)), *q = (double*)malloc(n*sizeof(double));
	double *dg = (double*)calloc(n, sizeof(double));
	for(f=0;f<dyn_fn;f++){
		dyn_face_t *F = dyn_f+f;
		g[F->i] += F->a*F->b; g[F->j] -= F->a*F->b;
		dg[F->i] += F->a; dg[F->j] += F->a;
	}
	for(i=0;i<n;i++){ x[i] = dyn_wd[(size_t)PINDX((treevorork4particletype*)(bp+i))]; if(!(dg[i] > 0)) dg[i] = 1; }
	{ double m = 0; for(i=0;i<n;i++) m += x[i]; m /= n; for(i=0;i<n;i++) x[i] -= m; }
#define DYN_APPLY(v, out) do{ for(i=0;i<n;i++) out[i] = 0; \
	for(f=0;f<dyn_fn;f++){ dyn_face_t *F = dyn_f+f; double t = F->a*(v[F->i]-v[F->j]); out[F->i] += t; out[F->j] -= t; } }while(0)
	DYN_APPLY(x, q);
	double gn = 0, rz = 0, rn = 0;
	for(i=0;i<n;i++){ r[i] = g[i] - q[i]; gn += g[i]*g[i]; }
	gn = sqrt(gn);
	for(i=0;i<n;i++){ z[i] = r[i]/dg[i]; pp[i] = z[i]; rz += r[i]*z[i]; rn += r[i]*r[i]; }
	int it = 0;
	while(gn > 0 && sqrt(rn) > tol*gn && it < maxit){
		DYN_APPLY(pp, q);
		double pq = 0; for(i=0;i<n;i++) pq += pp[i]*q[i];
		if(!(pq > 0)) break;
		double al = rz/pq, rz2 = 0; rn = 0;
		for(i=0;i<n;i++){ x[i] += al*pp[i]; r[i] -= al*q[i]; z[i] = r[i]/dg[i]; rz2 += r[i]*z[i]; rn += r[i]*r[i]; }
		double be = rz2/rz; rz = rz2;
		for(i=0;i<n;i++) pp[i] = z[i] + be*pp[i];
		it++;
	}
#undef DYN_APPLY
	{ double m = 0; for(i=0;i<n;i++) m += x[i]; m /= n; for(i=0;i<n;i++) x[i] -= m; }
	if(it > dyn_itmax) dyn_itmax = it;
	for(i=0;i<n;i++){
		size_t id = (size_t)PINDX((treevorork4particletype*)(bp+i));
		if(!isfinite(x[i])) x[i] = 0;
		dyn_wd[id] = x[i]; dyn_k[stage][id] = x[i];
	}
	/* residuals, validity */
	double dtlim = 1e30;
	for(f=0;f<dyn_fn;f++){
		dyn_face_t *F = dyn_f+f;
		double dx = x[F->i] - x[F->j], rr = dx - F->b;
		if(F->ext & 2) dyn_nbar++;
		if(F->ext & 1){
			dyn_r2e += rr*rr; dyn_b2e += F->b*F->b; dyn_ne++;
			dyn_dv2e += rr*rr/(4*F->d*F->d);
			dyn_vs2e += F->vstar_rel*F->vstar_rel;
		} else { dyn_r2o += rr*rr; dyn_b2o += F->b*F->b; dyn_no++; dyn_dv2o += rr*rr/(4*F->d*F->d); }
		double d2 = F->d*F->d, lim = (1-delta)*d2;
		double wr = fabs(F->dW)/d2; if(wr > dyn_wratio_max) dyn_wratio_max = wr;
		double m = lim - fabs(F->dW);
		/* d|dW|/dt - (1-delta) d(d^2)/dt */
		double grow = (F->dW > 0 ? dx : (F->dW < 0 ? -dx : fabs(dx))) - (1-delta)*2*F->d*F->dd;
		if(m <= 0) dyn_nbad++;
		else if(grow > 1e-30 && m/grow < dtlim) dtlim = m/grow;
	}
	free(x); free(g); free(r); free(z); free(pp); free(q); free(dg); free(imap);
	return dtlim;
}
/* Stage W = W_n + cdt*k[kst] (kst < 0: final RK4 combination with Dt = cdt),
 * shifted so min W = 0; w2old = w2. */
static void gfs_dynw2_set(treevorostressrk4particletype *sbp, int np, postype cdt, int kst){
	int i; double wmin = 1e300;
	for(i=0;i<np;i++){
		size_t id = (size_t)PINDX((treevorork4particletype*)(sbp+i));
		double k = (kst >= 0) ? dyn_k[kst][id]
			: (dyn_k[0][id] + 2*dyn_k[1][id] + 2*dyn_k[2][id] + dyn_k[3][id])/6.0;
		double W = (double)sbp[i].rk4.w2backup + (double)cdt*k;
		sbp[i].w2 = (postype)W;
		if(W < wmin) wmin = W;
	}
	for(i=0;i<np;i++){
		size_t id = (size_t)PINDX((treevorork4particletype*)(sbp+i));
		double k = (kst >= 0) ? dyn_k[kst][id]
			: (dyn_k[0][id] + 2*dyn_k[1][id] + 2*dyn_k[2][id] + dyn_k[3][id])/6.0;
		double W = (double)sbp[i].rk4.w2backup + (double)cdt*k - wmin;
		if(!(W > 0)) W = 0;   /* rounding only; sqrt(w2) is taken elsewhere */
		sbp[i].w2 = (postype)W; sbp[i].w2old = sbp[i].w2;
	}
}
static void gfs_dynw2_report(SimParameters *simpar, postype Dt, double dtlim, int bound){
	static int st = 0; static long nbind = 0;
	st++; if(bound) nbind++;
	if(MYID(simpar) != 0) return;
	fprintf(stderr, "[DYNW2] step=%d Dt=%.4e faces/stage=%ld ext=%ld relres_ext=%.3e relres_ord=%.3e relres_all=%.3e rms_dv_ext=%.3e rms_vstar_rel_ext=%.3e rms_dv_ext_force=%.3e rms_dv_ord=%.3e cg_it_max=%d maxdW/d2=%.3f invalid=%ld nbar=%ld rms_b_ord=%.3e dtlim=%.3e bound=%d nbind=%ld\n",
		st, (double)Dt, (dyn_ne + dyn_no)/4, dyn_ne/4,
		dyn_b2e > 0 ? sqrt(dyn_r2e/dyn_b2e) : 0.0,
		dyn_b2o > 0 ? sqrt(dyn_r2o/dyn_b2o) : 0.0,
		(dyn_b2e + dyn_b2o) > 0 ? sqrt((dyn_r2e + dyn_r2o)/(dyn_b2e + dyn_b2o)) : 0.0,
		dyn_ne > 0 ? sqrt(dyn_dv2e/dyn_ne) : 0.0,
		dyn_ne > 0 ? sqrt(dyn_vs2e/dyn_ne) : 0.0,
		dyn_fchk_n > 0 ? sqrt(dyn_fchk_s2/dyn_fchk_n) : 0.0,
		dyn_no > 0 ? sqrt(dyn_dv2o/dyn_no) : 0.0,
		dyn_itmax, dyn_wratio_max, dyn_nbad/4, dyn_nbar/4, dyn_no > 0 ? sqrt(dyn_b2o/dyn_no) : 0.0, dtlim, bound, nbind);
}
double getAccVoro2DBlend(SimParameters *simpar, postype xmin, postype ymin,
		postype xmax, postype ymax,
		postype OrderOfAccuracy, postype Courant, postype Gamma,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype))
		){
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d alpha wrapper entry\n", MYID(simpar)); fflush(stderr); }
	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	int mx, my;
	BASICCELL_MX(simpar) = mx = ceil((xmax-xmin)/cellsize);
	BASICCELL_MY(simpar) = my = ceil((ymax-ymin)/cellsize);
	VORO_BASICCELL(simpar) = (CellType*)my_malloc(sizeof(CellType)*mx*my);
	mkLinkedList2D(simpar, cellsize, xmin, ymin, xmax, ymax, paddingAllTreeParticles);
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d beta after mkLinkedList2D\n", MYID(simpar)); fflush(stderr); }
	/* GFS_DYN_W2: solve Wdot for this stage on the linked list just built. */
	if(gfs_dynw2_active){
		dyn_dtlim_last = gfs_dynw2_solve(simpar, dyn_stage_cur, Gamma, find2DNeighboringBP, find2DCellBP);
	}

	postype Dtime = getAccVoro2DBlend_impl(simpar, xmin, ymin, xmax, ymax,
		OrderOfAccuracy, Courant, Gamma,
		find2DNeighboringBP, find2DCellBP);
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d eta wrapper after impl\n", MYID(simpar)); fflush(stderr); }

	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d theta-A before BASICCELL free\n", MYID(simpar)); fflush(stderr); }
	my_free(VORO_BASICCELL(simpar));
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d theta-B after BASICCELL free\n", MYID(simpar)); fflush(stderr); }
	my_free(VORORK4_TBPP(simpar));
	if(MYID(simpar)<=1){ fprintf(stderr,"[FORCE_DBG] r%d theta wrapper after free\n", MYID(simpar)); fflush(stderr); }
	{
		postype TDtime;
		MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
		Dtime = TDtime;
	}
	if(MYID(simpar)==0){ fprintf(stderr,"[FORCE_DBG] iota wrapper after allreduce\n"); fflush(stderr); }
	return Dtime;
}


/* ================================================================
 *  getAccVoro2D_LagMFM (av_mode=4):
 *    Meshless force computation using MFM effective faces
 *    (Hopkins 2015 GIZMO).  Lagrangian limit: mass per particle is
 *    fixed, face flux carries pressure work only.
 *
 *    Effective face:
 *      A_ij^α = V_i² W_ij · (Ẽ_inv_i^{αβ} dx^β)
 *             + V_j² W_ji · (Ẽ_inv_j^{αβ} dx^β)
 *    (where Ẽ_inv is the inverse of the unnormalized E = Σ W dx⊗dx
 *     already stored in stress.E_inv_xx..yy by updateDenW2Pressure2D_LagMFM.)
 *
 *    Riemann:   pstar, vnstar from hllc_face_2d (first-order).
 *    Force on i: fx += -pstar * A_ij_x + τ·A_ij_x (viscous)
 *    Energy on i: die += -pstar * (vnstar - vn_i) * |A_ij|
 * ================================================================ */
double getAccVoro2D_LagMFM(SimParameters *simpar, postype xmin, postype ymin,
		postype xmax, postype ymax,
		postype OrderOfAccuracy, postype Courant, postype Gamma,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype))
		){
	treevorostressrk4particletype *bp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype Dtime = 1.e10;
	postype nu_phys = GAS_VISCOSITY(simpar);
	float alphavis = GAS_AlphaVis(simpar);
	float betavis  = GAS_BetaVis(simpar);
	float etavis   = GAS_ETAVIS(simpar) * SIMBOX(simpar).x.max / NX(simpar);
	float epsvis   = GAS_EPSVIS(simpar);
#if LAGMFM_PURE_GIZMO
	/* Pure Hopkins(2015): no Monaghan AV / NS viscosity. */
	(void)nu_phys; (void)alphavis; (void)betavis; (void)etavis; (void)epsvis;
#endif

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	int mx, my;
	BASICCELL_MX(simpar) = mx = ceil((xmax-xmin)/cellsize);
	BASICCELL_MY(simpar) = my = ceil((ymax-ymin)/cellsize);
	CellType *cells = (VORO_BASICCELL(simpar) = (CellType*)my_malloc(sizeof(CellType)*mx*my));
	mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax, paddingAllTreeParticles);

	postype invcs = 1.0/cellsize;

#if defined(LAGMFV)
	/* Reset MFV mass-flux accumulator at start of every force eval. */
	{ int k; for(k=0; k<nbp; k++) bp[k].stress.mass_flux_accum = 0.0; }
#endif

	int iy;
#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
	for(iy=0; iy<my; iy++){
		int ix;
		for(ix=0; ix<mx; ix++){
			struct linkedlisttype *li = cells[ix + mx*iy].link;
			while(li){
				treevorostressrk4particletype *ibp = (treevorostressrk4particletype*)li;
				int iwall = (PINDX((treevorork4particletype*)ibp) == MAX_INDEX);
				if(iwall || IS_FLAG_ON(li,BoundaryGhostflag)){
					li = li->next;
					continue;
				}

				postype ibp_vx  = ibp->vx;
				postype ibp_vy  = ibp->vy;
				postype ibp_cs  = ibp->csound;
				postype ibp_P   = ibp->pressure;
				postype ibp_rho = ibp->den;
				postype Vi      = ibp->volume;
				postype h_i     = ibp->stress.h_mfm;
				if(h_i <= 0) h_i = LAGMFM_ETA * sqrt(Vi > 0 ? Vi : cellsize*cellsize);
				postype Ei_xx = ibp->stress.E_inv_xx;
				postype Ei_xy = ibp->stress.E_inv_xy;
				postype Ei_yx = ibp->stress.E_inv_yx;
				postype Ei_yy = ibp->stress.E_inv_yy;

				postype fx=0, fy=0, die=0;
				postype dt_cell = 1.e10;

				/* Neighbor search: up to 2 max(h_i, h_neighbor_max).
				 * We don't know h_j a priori, so use 2*h_i and validate via
				 * per-pair 2*max(h_i,h_j) cutoff inside the inner loop. */
				postype two_h_i = 2.0 * h_i;
				int nbr = (int)ceil(two_h_i * invcs) + 1;
				if(nbr < 1) nbr = 1;
				if(nbr > 10) nbr = 10;

				int jy;
				for(jy = iy-nbr; jy <= iy+nbr; jy++){
					if(jy < 0 || jy >= my) continue;
					int jx;
					for(jx = ix-nbr; jx <= ix+nbr; jx++){
						if(jx < 0 || jx >= mx) continue;
						struct linkedlisttype *lj = cells[jx + mx*jy].link;
						while(lj){
							treevorostressrk4particletype *jbp =
									(treevorostressrk4particletype*)lj;
							if((treevorork4particletype*)jbp == (treevorork4particletype*)ibp){
								lj = lj->next;
								continue;
							}
							int jwall = (PINDX((treevorork4particletype*)jbp) == MAX_INDEX);

							postype dx = jbp->x - ibp->x;
							postype dy = jbp->y - ibp->y;
							postype r2 = dx*dx + dy*dy;

							postype h_j = jbp->stress.h_mfm;
							if(h_j <= 0) h_j = h_i;
							postype h_max = h_i > h_j ? h_i : h_j;
							postype two_h_max = 2.0*h_max;
							if(r2 > two_h_max*two_h_max){
								lj = lj->next;
								continue;
							}
							postype r = sqrt(r2);

							/* Effective face area vector (antisymmetric in i↔j).
							 * Wall-ghost: cannot use j's E_inv (unmirrored), so
							 * use only the i-side contribution.
							 *
							 * GIZMO compute_finitevol_faces.h: when |V_i-V_j|/min(V)/NUMDIMS > 1.25
							 * (2D threshold = 2.5), switch from (V_i, V_j) weights to a
							 * symmetric volume-centered weight to keep the face well-behaved
							 * at sharp density jumps.  At KH ρ=1↔2 contact, V ratio ≈ 2 —
							 * on the edge, triggers intermittently. */
							postype W_ij = mfm_W_wendland2d(r, h_i);
							postype W_ji = mfm_W_wendland2d(r, h_j);
							postype Vj   = jbp->volume;
							postype wt_i, wt_j;
							{
								postype Vmin = (Vi < Vj) ? Vi : Vj;
								postype Vabs = Vi - Vj; if(Vabs < 0) Vabs = -Vabs;
								/* 2D: NUMDIMS=2, threshold 2*1.25 = 2.5 */
								if(Vmin > 0 && (Vabs/Vmin) > (postype)2.5){
									postype denom = Vi*W_ij + Vj*W_ji;
									postype wcomm = (denom > 0) ? (Vi*Vj*(W_ij+W_ji)/denom) : Vi;
									wt_i = wt_j = wcomm;
								} else {
									wt_i = Vi;
									wt_j = Vj;
								}
							}
							postype Vi2 = wt_i;
							postype Vj2 = wt_j;
							postype Ej_xx = jbp->stress.E_inv_xx;
							postype Ej_xy = jbp->stress.E_inv_xy;
							postype Ej_yx = jbp->stress.E_inv_yx;
							postype Ej_yy = jbp->stress.E_inv_yy;

							postype Ax_i = Vi2 * W_ij * (Ei_xx*dx + Ei_xy*dy);
							postype Ay_i = Vi2 * W_ij * (Ei_yx*dx + Ei_yy*dy);
							postype Ax_j, Ay_j;
							if(jwall){
								Ax_j = 0;
								Ay_j = 0;
							} else {
								Ax_j = Vj2 * W_ji * (Ej_xx*dx + Ej_xy*dy);
								Ay_j = Vj2 * W_ji * (Ej_yx*dx + Ej_yy*dy);
							}
							postype Ax = Ax_i + Ax_j;
							postype Ay = Ay_i + Ay_j;
							postype Amag2 = Ax*Ax + Ay*Ay;
							if(Amag2 < 1e-30){
								lj = lj->next;
								continue;
							}
							postype Amag = sqrt(Amag2);
							postype nx_hat = Ax / Amag;
							postype ny_hat = Ay / Amag;

							postype jbp_vx = jbp->vx;
							postype jbp_vy = jbp->vy;
							postype jbp_cs = jbp->csound;
							postype jbp_P  = jbp->pressure;
							postype jbp_rho = jbp->den;

							/* GIZMO default (hydro_core_meshless.h): equal-weight midpoint,
							 * s_star_ij = 0 → s_i = s_j = 0.5·r, face at arithmetic mid.
							 * (Hopkins 2015 Eq. 20 h-weighted form is only used in special
							 * branches; main MFM loop uses 0.5.) */
							postype hdx = 0.5*dx, hdy = 0.5*dy;

							postype pL_rec  = ibp_P   + ibp->stress.dPdx*hdx   + ibp->stress.dPdy*hdy;
							postype pR_rec  = jbp_P   - jbp->stress.dPdx*hdx   - jbp->stress.dPdy*hdy;
							postype vxL_rec = ibp_vx  + ibp->stress.gUxx*hdx   + ibp->stress.gUxy*hdy;
							postype vxR_rec = jbp_vx  - jbp->stress.gUxx*hdx   - jbp->stress.gUxy*hdy;
							postype vyL_rec = ibp_vy  + ibp->stress.gUyx*hdx   + ibp->stress.gUyy*hdy;
							postype vyR_rec = jbp_vy  - jbp->stress.gUyx*hdx   - jbp->stress.gUyy*hdy;
							postype rhoL_rec= ibp_rho + ibp->stress.dRhodx*hdx + ibp->stress.dRhody*hdy;
							postype rhoR_rec= jbp_rho - jbp->stress.dRhodx*hdx - jbp->stress.dRhody*hdy;

							/* GIZMO reconstruct_face_states (reimann.h:188-237): asymmetric
							 * pair-wise limiter with fac_minmax=0.5, fac_meddev=0.375.
							 * Our convention: L=from i, R=from j.  GIZMO convention opposite
							 * (Q_R from i, Q_L from j) — role-swap the clamp logic below.
							 *
							 *   Qmed = 0.5*(Q_i + Q_j)
							 *   Qmax_eff = Qmax + 0.5·(Qmax-Qmin)  Qmin_eff = Qmin - 0.5·(Qmax-Qmin)
							 *   Qmed_max = min(Qmed + 0.375·(Qmax-Qmin), Qmax_eff)
							 *   Qmed_min = max(Qmed - 0.375·(Qmax-Qmin), Qmin_eff)
							 *
							 * For Q_i<Q_j:
							 *   L (from i, low side): clamp to [Qmin_eff, Qmed_max]
							 *   R (from j, high side): clamp to [Qmed_min, Qmax_eff]
							 * Q_i>Q_j: swap roles. */
#define GIZMO_PAIRLIM(QL, QR, Qi, Qj) do {                                   \
    if((Qi) != (Qj)) {                                                        \
        postype _Qmed = (postype)0.5 * ((Qi) + (Qj));                         \
        postype _Qmin, _Qmax;                                                 \
        if((Qi) < (Qj)) { _Qmin = (Qi); _Qmax = (Qj); }                       \
        else            { _Qmin = (Qj); _Qmax = (Qi); }                       \
        postype _dQ  = _Qmax - _Qmin;                                         \
        postype _f1  = (postype)0.5   * _dQ;                                  \
        postype _f2  = (postype)0.375 * _dQ;                                  \
        postype _Qmax_eff = _Qmax + _f1;                                      \
        postype _Qmin_eff = _Qmin - _f1;                                      \
        postype _Qmed_max = _Qmed + _f2;                                      \
        postype _Qmed_min = _Qmed - _f2;                                      \
        if(_Qmed_max > _Qmax_eff) _Qmed_max = _Qmax_eff;                      \
        if(_Qmed_min < _Qmin_eff) _Qmed_min = _Qmin_eff;                      \
        if((Qi) < (Qj)) {                                                      \
            if((QL) < _Qmin_eff) (QL) = _Qmin_eff;                            \
            if((QL) > _Qmed_max) (QL) = _Qmed_max;                            \
            if((QR) > _Qmax_eff) (QR) = _Qmax_eff;                            \
            if((QR) < _Qmed_min) (QR) = _Qmed_min;                            \
        } else {                                                               \
            if((QL) > _Qmax_eff) (QL) = _Qmax_eff;                            \
            if((QL) < _Qmed_min) (QL) = _Qmed_min;                            \
            if((QR) < _Qmin_eff) (QR) = _Qmin_eff;                            \
            if((QR) > _Qmed_max) (QR) = _Qmed_max;                            \
        }                                                                      \
    }                                                                          \
} while(0)
							if(!jwall){
								GIZMO_PAIRLIM(pL_rec,   pR_rec,   ibp_P,   jbp_P);
								GIZMO_PAIRLIM(vxL_rec,  vxR_rec,  ibp_vx,  jbp_vx);
								GIZMO_PAIRLIM(vyL_rec,  vyR_rec,  ibp_vy,  jbp_vy);
								GIZMO_PAIRLIM(rhoL_rec, rhoR_rec, ibp_rho, jbp_rho);
							}
#undef GIZMO_PAIRLIM

							/* Wall ghost: j-side gradients unmirrored → use
							 * central state on both sides to avoid artifacts. */
							if(jwall){
								pL_rec   = ibp_P;
								vxL_rec  = ibp_vx;
								vyL_rec  = ibp_vy;
								rhoL_rec = ibp_rho;
								pR_rec   = jbp_P;
								vxR_rec  = jbp_vx;
								vyR_rec  = jbp_vy;
								rhoR_rec = jbp_rho;
							}
							/* Safety floor for reconstructed ρ, P (HLLC requires >0). */
							if(rhoL_rec <= 0) rhoL_rec = ibp_rho;
							if(rhoR_rec <= 0) rhoR_rec = jbp_rho;
							if(pL_rec   <= 0) pL_rec   = ibp_P;
							if(pR_rec   <= 0) pR_rec   = jbp_P;

							/* Project reconstructed velocities to the normal */
							postype vnL_lab = vxL_rec*nx_hat + vyL_rec*ny_hat;
							postype vnR_lab = vxR_rec*nx_hat + vyR_rec*ny_hat;

							postype pL = pL_rec;
							postype pR = pR_rec;
							postype rhoL = rhoL_rec;
							postype rhoR = rhoR_rec;
							/* Sound speed uses reconstructed ρ, P */
							postype cL = sqrt(Gamma * pL / rhoL);
							postype cR = sqrt(Gamma * pR / rhoR);

							/* GIZMO default (hydro_core_meshless.h:86-102):
							 * equal-weight face velocity w = 0.5·(v_i + v_j). */
							postype wx = 0.5*(ibp_vx + jbp_vx);
							postype wy = 0.5*(ibp_vy + jbp_vy);
							postype wn = wx*nx_hat + wy*ny_hat;

							postype pstar, vnstar_lab;
							if(jwall){
								/* Wall face: bypass Riemann, use central
								 * pressure and v_n = 0 (wall enforces no
								 * normal flux). */
								pstar       = 0.5*(pL + pR);
								vnstar_lab  = 0;
							} else {
								hllc_face_2d_rest_frame(rhoL, pL, vnL_lab, cL,
								                        rhoR, pR, vnR_lab, cR,
								                        wn, Gamma,
								                        &pstar, &vnstar_lab);
							}

#if !LAGMFM_PURE_GIZMO
							/* NON-GIZMO: Monaghan AV (SPH-style) add-on.
							 * Disabled in pure Hopkins(2015) mode. */
							if(alphavis > 0 && !jwall){
								postype uij_x = jbp_vx - ibp_vx;
								postype uij_y = jbp_vy - ibp_vy;
								postype er_x  = dx/r;
								postype er_y  = dy/r;
								postype rvel  = er_x*uij_x + er_y*uij_y;
								if(rvel < 0){
									postype wcomp = sqrt(ibp->w2) +
									                sqrt(((treevorork4particletype*)jbp)->w2);
									postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
									postype drampScale  = r/scaleFactor;
									postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
									postype meanden = 0.5*(ibp_rho + jbp_rho);
									postype meanCs  = 0.5*(ibp_cs  + jbp_cs);
									pstar += (-alphavis*meanCs*mu + betavis*mu*mu)*meanden;
								}
							}
#endif
							/* NS viscous traction (GIZMO-absent; gated).
							 * τ in stress.tauxx..tauyy is -νρS. */
							postype tau_A_x = 0, tau_A_y = 0;
#if !LAGMFM_PURE_GIZMO
							if(!jwall){
								postype txx_f = 0.5*(ibp->stress.tauxx + jbp->stress.tauxx);
								postype txy_f = 0.5*(ibp->stress.tauxy + jbp->stress.tauxy);
								postype tyy_f = 0.5*(ibp->stress.tauyy + jbp->stress.tauyy);
								/* τ_NS = -τ_code */
								tau_A_x = -(txx_f*Ax + txy_f*Ay);
								tau_A_y = -(txy_f*Ax + tyy_f*Ay);
							}
#endif

							/* Force: -pstar * A  (pure MFM); viscous adds zero when pure. */
							fx += -pstar * Ax + tau_A_x;
							fy += -pstar * Ay + tau_A_y;

#if defined(LAGMFV)
							/* MFV (Hopkins 2015 Sec 2.5, GIZMO hydro_core_meshless.h):
							 *   m_flux = rho_up * (v_n_star - w_n) * Adotn    (+ out of i)
							 *   rho_up, vt_up selected upwind by contact direction.
							 *   Force: -m_flux * v_up   (momentum advection)
							 *   Energy: -m_flux * (e_tot + P_up/rho_up)  (enthalpy flux)
							 * Mass change accumulated in stress.mass_flux_accum;
							 * integrator updates particle mass each half-step.   */
							if(!jwall){
								postype vn_rel = vnstar_lab - wn;
								int upL_mfv = (vn_rel >= 0);
								postype rho_up = upL_mfv ? rhoL_rec : rhoR_rec;
								postype p_up   = upL_mfv ? pL : pR;
								postype vx_up_mfv = upL_mfv ? vxL_rec : vxR_rec;
								postype vy_up_mfv = upL_mfv ? vyL_rec : vyR_rec;

								postype Adotn = Ax*nx_hat + Ay*ny_hat;
								postype m_flux = rho_up * vn_rel * Adotn;

								fx += -m_flux * vx_up_mfv;
								fy += -m_flux * vy_up_mfv;

								postype e_tot = 0.5*(vx_up_mfv*vx_up_mfv + vy_up_mfv*vy_up_mfv)
								               + p_up/((Gamma - 1.0)*rho_up);
								die += -m_flux * (e_tot + p_up/rho_up);

								ibp->stress.mass_flux_accum += -m_flux;
							}
#endif

							/* ============================================
							 * D-B4 Full face velocity + viscous heating.
							 *
							 * Newton 3rd law & energy conservation check:
							 *
							 *   Per face,  A_ij is antisymmetric (A_ji = -A_ij)
							 *   and τ_face, pstar are symmetric in (i,j).
							 *   Hence  F_ij + F_ji = 0  (checked).
							 *
							 *   Total viscous heating per face:
							 *     die_i + die_j = (τ_NS·A_ij)·(v_face - v_i)
							 *                   + (τ_NS·A_ji)·(v_face - v_j)
							 *                   = (τ_NS·A_ij)·(v_j - v_i).
							 *   Total kinetic-energy change per face:
							 *     dKE_i + dKE_j = F_ij·v_i + F_ji·v_j
							 *                   = (τ_NS·A_ij)·(v_i - v_j).
							 *   Sum: 0  ⇒ energy conserved.
							 *   Since τ_NS is symmetric negative semidefinite
							 *   on the shear it dissipates v_j-v_i in the
							 *   correct direction — viscous heating ≥ 0.
							 *
							 * Full face velocity (normal + tangential):
							 *   v_face = vnstar · n̂ + v_t · t̂
							 * Hopkins (2015) §2.5: tangential velocity is
							 * **passively advected** across the contact wave.
							 * Upwind rule based on the sign of (vnstar - wn):
							 *   (vnstar - wn) > 0  ⇒ contact moves toward R,
							 *                       L-state passes through → v_t_L
							 *   (vnstar - wn) < 0  ⇒ contact moves toward L,
							 *                       R-state passes through → v_t_R
							 * ============================================ */
							postype tx_hat = -ny_hat;
							postype ty_hat =  nx_hat;
							postype vtL = vxL_rec*tx_hat + vyL_rec*ty_hat;
							postype vtR = vxR_rec*tx_hat + vyR_rec*ty_hat;
							/* wn already defined above; upwind by contact direction
							 * in the face rest frame. */
							postype vt_up = (vnstar_lab - wn) >= 0 ? vtL : vtR;
							postype vfx = vnstar_lab * nx_hat + vt_up * tx_hat;
							postype vfy = vnstar_lab * ny_hat + vt_up * ty_hat;

							/* D-B6 Wall slip option:
							 *   Free-slip (default):  v_face keeps the
							 *     particle's tangential velocity
							 *     (approximated by the avg above, which for
							 *      a wall pair is 0.5*v_i_tan in the limit
							 *      v_j = mirrored v_i_tan).
							 *   No-slip (LAGMFM_WALL_NOSLIP=1): zero the
							 *     face velocity entirely at walls. */
							if(jwall){
#if LAGMFM_WALL_NOSLIP
								vfx = 0;
								vfy = 0;
#else
								/* Free-slip: tangential = v_i, normal = 0 */
								postype vti = ibp_vx*tx_hat + ibp_vy*ty_hat;
								vfx = vti*tx_hat;
								vfy = vti*ty_hat;
#endif
							}

							die += -pstar*((vfx - ibp_vx)*Ax + (vfy - ibp_vy)*Ay);
							/* Viscous heating: (τ_NS·A) · (v_face - v_i) */
							die += tau_A_x*(vfx - ibp_vx) + tau_A_y*(vfy - ibp_vy);

							/* Signal velocity for CFL (Hopkins 2015, eq. 9).
							 *   dt_i = C · h_i / vsig,
							 *   vsig = c_L + c_R - min(0, (v_j-v_i)·r̂)
							 * Uses kernel bandwidth h_i as length scale. */
							postype dvx = jbp_vx - ibp_vx;
							postype dvy = jbp_vy - ibp_vy;
							postype er_x = dx/r;
							postype er_y = dy/r;
							postype VdotR = dvx*er_x + dvy*er_y;
							postype vsig = cL + cR - MIN(0, VdotR);
							postype dt_face = Courant * h_i / vsig;
							if(dt_face < dt_cell) dt_cell = dt_face;

#if !LAGMFM_PURE_GIZMO
							/* CD10 shock switch tracking (non-GIZMO). */
							if(!jwall){
								if(vsig > ibp->stress.vsig_max)
									ibp->stress.vsig_max = vsig;
							}
#endif

							lj = lj->next;
						}
					}
				}

#if !LAGMFM_PURE_GIZMO
				/* Viscous CFL (NS + CD10; GIZMO-absent, gated). */
				{
					postype h_eff = sqrt(Vi);
					postype nu_cd = ibp->stress.alpha_cd * h_eff * ibp_cs;
					postype nu_eff = fmax(nu_phys, nu_cd);
					if(nu_eff > 0){
						postype dt_visc = 0.5*h_eff*h_eff/nu_eff;
						if(dt_visc < dt_cell) dt_cell = dt_visc;
					}
				}
#endif

				ibp->die = die / ibp->mass;  /* store as rate per unit mass? */
				/* Actually die accumulated above is m_i * de/dt.  For consistency
				 * with the blend code convention (ibp_rk4->die = dE/dt), store
				 * die as the total rate, not per-mass.  We must match the
				 * integrator which does: ie += die*Dtime. */
				ibp->die = die;
				ibp->ax  = fx / ibp->mass;
				ibp->ay  = fy / ibp->mass;
				ibp->dt  = dt_cell;
				if(dt_cell < Dtime) Dtime = dt_cell;

				li = li->next;
			}
		}
	}

	my_free(VORO_BASICCELL(simpar));
	my_free(VORORK4_TBPP(simpar));
	{
		postype TDtime;
		MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
		Dtime = TDtime;
	}
	return Dtime;
}

double getAccVoro2D_rt(SimParameters *simpar, postype xmin, postype ymin,
		postype xmax, postype ymax,
		postype OrderOfAccuracy, postype Courant, postype Gamma,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype))
		){
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	int isave = -1;
    postype Dtime = 1.e10;
	int nx=NX(simpar);


	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;
	postype cellsize;
	cellsize = BASICCELL_CELLWIDTH(simpar);
    int mx, my;
    BASICCELL_MX(simpar) = mx = ceil((xmax-xmin)/cellsize);
    BASICCELL_MY(simpar) = my = ceil((ymax-ymin)/cellsize);
	CellType *cells = (VORO_BASICCELL(simpar)= (CellType*)my_malloc(sizeof(CellType)*mx*my));
	mkLinkedList2D(simpar, cellsize,xmin,ymin,xmax,ymax, paddingAllTreeParticles);


	postype dtold = GAS_dtold(simpar);



	float alphavis = GAS_AlphaVis(simpar);
	float betavis = GAS_BetaVis(simpar);
	float etavis = GAS_ETAVIS(simpar) * Lx/NX(simpar);
	float epsvis = GAS_EPSVIS(simpar);


//	DEBUGPRINT("P%d has viscosity parameters %g %g\n", MYID(simpar),alphavis, betavis);

    int iy;
#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
    for(iy=0;iy<my;iy++){
    	int mp=1000;
    	Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
    	postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
		int ix;
        for(ix=0;ix<mx;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighboringBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
			int i;
            for(i=0;i<np;i++){

                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i); 
                center.csound = p[i].csound;
                center.w2 = p[i].w2;

				treevorork4particletype *ibp = p[i].bp;
				ibp->dt = 1.e10; // initialization of dt

                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//                ibp->volume = Area2DPolygon(vorocorner, mp);
				// to use registers
				postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
				ibp_vx = ibp->vx;
				ibp_vy = ibp->vy;
				ibp_csound = ibp->csound;
				ibp_pressure = ibp->pressure;
				ibp_den = ibp->den;


				Voro2D_Corner *tmp,*tmp2;
				tmp = vorocorner;
				int j;
				double die, dte,dke,fx,fy;
				die = dte = dke = fx = fy = 0;
				do {
					/*
					if(tmp->upperrelated <0) {
						tmp = vorocorner;
						do { 
							treevorork4particletype *jbp = (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
							DEBUGPRINT("P%d has p%d :neighbor %d : %g %g : %g %g\n", 
									MYID(simpar), center.indx, tmp->upperrelated, ibp->x,ibp->y,jbp->x, jbp->y);
						} while(tmp);
						exit(99);
					}
					*/
					if(tmp->upperrelated >=0)
					{
						// to use registers
						treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
						postype jbp_vx = jbp->vx;
						postype jbp_vy = jbp->vy;
						postype jbp_csound = jbp->csound;
                        postype jbp_pressure = jbp->pressure;
//						postype jbp_pressure = getNeighborPressure(jbp,ibp); // to consider the wallflag
						postype jbp_den = jbp->den;

						Voro2D_point line; 
	                    tmp2 = tmp->upperlink; 
						line.x = tmp2->x - tmp->x; 
						line.y = tmp2->y - tmp->y;
	                    Voro2D_point dS = voro2D_norm(&line); 
						postype facearea = Vec2DLength(tmp,tmp2); 
						dS.x = facearea*dS.x;
						dS.y = facearea*dS.y;

						/*
						postype pi = getPressure2D(
								ibp_pressure,jbp_pressure, tmp, neighwork, OrderOfAccuracy);
								*/
						postype pi = VoroRK4_Pressure2D(
								ibp_pressure,jbp_pressure, tmp, neighwork, simpar, LAG);

						Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

						postype dramp = sqrt(Vec2DDotP(&dr, &dr));
						Voro2D_point er;
						er.x = dr.x/dramp;
						er.y = dr.y/dramp;

						Voro2D_point uij,ua,ub;


						uij.x = (jbp_vx - ibp_vx); 
						uij.y = (jbp_vy - ibp_vy);

						// artificial bulk viscosity
						{
							postype rvel = Vec2DDotP(&er, &uij);
							if(rvel<0){
								postype wcomp = 0.5*(sqrt(ibp->w2hydro)+sqrt(jbp->w2hydro));
								postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
								postype drampScale = dramp/wcomp;
								postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
								postype meanden = 0.5*(ibp_den + jbp_den);
								postype meanCsound = 0.5*(ibp_csound + jbp_csound);

								/*
								if(center.indx == 58443){
									DEBUGPRINT("p(%ld,%ld): has viscos: wcomp= %g drampScale= %g mu= %g meanden= %g meanCsound= %g :: pi= %g  dpi= %g\n", 
											PINDX(ibp)%256, PINDX(ibp)/256, wcomp, drampScale, mu, meanden, meanCsound, 
											pi, (-alphavis * meanCsound*mu + betavis*mu*mu)*meanden);
								}
								*/

								pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
							}
						}

						// for the internal energy
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);

						die += -pi * Vec2DDotP(&uradix_ui,&dS);

						// for the total energy
						ua.x = ibp_vx + uradix_ui.x;
						ua.y = ibp_vy + uradix_ui.y;
						dte += -pi*Vec2DDotP(&ua, &dS);

						// for the kinetic energy 
						ub.x = ibp_vx;
						ub.y = ibp_vy;
						dke += -pi*Vec2DDotP(&ub, &dS);

						// for the force 
						fx += -pi * dS.x;
						fy += -pi * dS.y;

						/*
						if(center.indx == 58443)
						{
							DEBUGPRINT("p(%ld,%ld): xy= %g %g has ax/y= %g %g pij= %g dS= %g %g pi= %g : p%lu rj= %g %g pj= %g :: jindx= (%ld,%ld)\n", 
									PINDX(ibp)%256, PINDX(ibp)/256,
									ibp->x,ibp->y,
									fx/ibp->mass,fy/ibp->mass,
									pi,dS.x,dS.y, ibp_pressure, PINDX(jbp),jbp->x, jbp->y, jbp_pressure, PINDX(jbp)%256, PINDX(jbp)/256);
						}
						*/

						Voro2D_point dv;
						dv.x = (jbp_vx - ibp_vx); 
						dv.y = (jbp_vy - ibp_vy); 

						postype VdotR = Vec2DDotP(&dv,&er);
						postype vsig = (jbp_csound + ibp_csound - MIN(0, VdotR));
						postype dramp_cfl = fmax(dramp, 0.25*sqrt(ibp->volume));
						postype dt = 2*Courant*dramp_cfl/vsig;
                        if(isnan(dt)){
                            DEBUGPRINT("P%d has error dt %d p(%ld,%ld) x/y= %g %g : %g %g : %g %g : %g : dv.xy= %g %g for p(%ld,%ld)\n",
                                    MYID(simpar), i, PINDX(p+i)%nx, PINDX(p+i)/nx,
									p[i].x, p[i].y, dramp, vsig,jbp_csound, ibp_csound, VdotR, dv.x, dv.y,
									PINDX(jbp)%nx, PINDX(jbp)/nx);
//							DEBUGGING(simpar);
							dt = 1e-10;
                        }
                        ibp->dt = MIN(ibp->dt,dt);
                        if(dt < Dtime){
                            Dtime = dt;
                            // isave = id;
                        }
                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
               	ibp->die = die;

                ibp->ax = fx/ibp->mass;
                ibp->ay = fy/ibp->mass;

				/*
				if(center.indx == 58443) 
				{
					DEBUGPRINT("+p%ld has ax/y= %g %g xy= %g %g : vxy= %g %g ::: rho= %g\n", PINDX(ibp),ibp->ax,ibp->ay, ibp->x, ibp->y,
							ibp->vx, ibp->vy, ibp->den);
					exit(0);
				}
				*/

                if(isnan(fx)){
                    DEBUGPRINT("P%d has nan %d : %d %d : %g %g %ld in xymin= %g %g with p= %g\n",
                            MYID(simpar), i, ix,iy, ibp->x,ibp->y, PINDX(ibp),xmin, ymin,
							ibp->pressure);
					exit(0);
                }

            }
            free(p);free(neighbors); free(neighwork);

        }
        free(vorocorner);
    }
	my_free(VORO_BASICCELL(simpar));
	my_free(VORORK4_TBPP(simpar));
	{
		postype TDtime;
        MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
        Dtime = TDtime;
	}
	return Dtime;
}
double getAccVoro2D(SimParameters *simpar, postype xmin, postype ymin, 
		postype xmax, postype ymax,
		postype OrderOfAccuracy, postype Courant, postype Gamma,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighboringBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		){
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	int isave = -1;
    postype Dtime = 1.e10;
	int nx = NX(simpar);


	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;
	postype cellsize;
	cellsize = BASICCELL_CELLWIDTH(simpar);
    int mx, my;
    BASICCELL_MX(simpar) = mx = ceil((xmax-xmin)/cellsize);
    BASICCELL_MY(simpar) = my = ceil((ymax-ymin)/cellsize);
	CellType *cells = (VORO_BASICCELL(simpar)= (CellType*)my_malloc(sizeof(CellType)*mx*my));
	mkLinkedList2D(simpar, cellsize,xmin,ymin,xmax,ymax, paddingAllTreeParticles);


	postype dtold = GAS_dtold(simpar);



	float alphavis = GAS_AlphaVis(simpar);
	float betavis = GAS_BetaVis(simpar);
	float etavis = GAS_ETAVIS(simpar) * Lx/NX(simpar);
	float epsvis = GAS_EPSVIS(simpar);


//	DEBUGPRINT("P%d has viscosity parameters %g %g\n", MYID(simpar),alphavis, betavis);

    int iy;
#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
    for(iy=1;iy<my-1;iy++){
    	int mp=1000;
    	Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
    	postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
		int ix;
        for(ix=1;ix<mx-1;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighboringBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
			int i;
            for(i=0;i<np;i++){

                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i); 
                center.csound = p[i].csound;
                center.w2 = p[i].w2;

				treevorork4particletype *ibp = p[i].bp;
				ibp->dt = 1.e10; // initialization of dt

                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//                ibp->volume = Area2DPolygon(vorocorner, mp);
				// to use registers
				postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
				ibp_vx = ibp->vx;
				ibp_vy = ibp->vy;
				ibp_csound = ibp->csound;
				ibp_pressure = ibp->pressure;
				ibp_den = ibp->den;


				Voro2D_Corner *tmp,*tmp2;
				tmp = vorocorner;
				int j;
				double die, dte,dke,fx,fy;
				die = dte = dke = fx = fy = 0;
				do {
					if(tmp->upperrelated >=0)
					{
						// to use registers
						treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
						postype jbp_vx = jbp->vx;
						postype jbp_vy = jbp->vy;
						postype jbp_csound = jbp->csound;
						postype jbp_pressure = jbp->pressure;
						postype jbp_den = jbp->den;

						Voro2D_point line; 
	                    tmp2 = tmp->upperlink; 
						line.x = tmp2->x - tmp->x; 
						line.y = tmp2->y - tmp->y;
	                    Voro2D_point dS = voro2D_norm(&line); 
						postype facearea = Vec2DLength(tmp,tmp2); 
						dS.x = facearea*dS.x;
						dS.y = facearea*dS.y;

						/*
						postype pi = getPressure2D(
								ibp_pressure,jbp_pressure, tmp, neighwork, OrderOfAccuracy);
								*/
						postype pi = VoroRK4_Pressure2D(
								ibp_pressure,jbp_pressure, tmp, neighwork, simpar, RT);

						Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

						postype dramp = sqrt(Vec2DDotP(&dr, &dr));
						Voro2D_point er;
						er.x = dr.x/dramp;
						er.y = dr.y/dramp;

						Voro2D_point uij,ua,ub;
						uij.x = (jbp_vx - ibp_vx); 
						uij.y = (jbp_vy - ibp_vy);

						{
							postype rvel = Vec2DDotP(&er, &uij);
							if(rvel<0){
								postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
								postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
								postype drampScale = dramp/scaleFactor;
								postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
								postype meanden = 0.5*(ibp_den + jbp_den);
								postype meanCsound = 0.5*(ibp_csound + jbp_csound);
								pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
							}
						}

						// for the internal energy
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);
						die += -pi * Vec2DDotP(&uradix_ui,&dS);

						// for the total energy
						ua.x = ibp_vx + uradix_ui.x;
						ua.y = ibp_vy + uradix_ui.y;
						dte += -pi*Vec2DDotP(&ua, &dS);

						// for the kinetic energy
						ub.x = ibp_vx;
						ub.y = ibp_vy;
						dke += -pi*Vec2DDotP(&ub, &dS);

						// for the force
						fx += -pi * dS.x;
						fy += -pi * dS.y;

						/*
						if(center.indx == 130816)
						{
							DEBUGPRINT("p(%ld,%ld): xy= %g %g has ax/y= %g %g pij= %g dS= %g %g pi= %g : p%lu rj= %g %g pj= %g :: jindx= (%ld,%ld)\n", 
									PINDX(ibp)/256, PINDX(ibp)%256,
									ibp->x,ibp->y,
									fx/ibp->mass,fy/ibp->mass,
									pi,dS.x,dS.y, ibp_pressure, PINDX(jbp),jbp->x, jbp->y, jbp_pressure, PINDX(jbp)/256, PINDX(jbp)%256);
						}
						*/

						Voro2D_point dv;
						dv.x = (jbp_vx - ibp_vx); 
						dv.y = (jbp_vy - ibp_vy); 

						postype VdotR = Vec2DDotP(&dv,&er);
						postype vsig = (jbp_csound + ibp_csound - MIN(0, VdotR));
						postype dramp_cfl = fmax(dramp, 0.25*sqrt(ibp->volume));
						postype dt = 2*Courant*dramp_cfl/vsig;
                        if(isnan(dt)){
                            DEBUGPRINT("P%d has error dt %d %ld x/y= %g %g : %g %g : %g %g : %g : dv.xy= %g %g\n",
                                    MYID(simpar), i, PINDX(p+i), p[i].x, p[i].y, dramp, vsig,jbp_csound, ibp_csound, VdotR, dv.x, dv.y);
                            dt = 1e-10;
                        }
                        ibp->dt = MIN(ibp->dt,dt);
                        if(dt < Dtime){
                            Dtime = dt;
                            // isave = id;
                        }
                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
               	ibp->die = die;
                ibp->ax = fx/ibp->mass;
                ibp->ay = fy/ibp->mass;

				/*
				if(center.indx == 130816) 
				{
					DEBUGPRINT("+p%ld has ax/y= %g %g xy= %g %g : vxy= %g %g ::: rho= %g\n", PINDX(ibp),ibp->ax,ibp->ay, ibp->x, ibp->y,
							ibp->vx, ibp->vy, ibp->den);
							
				}
				*/

                if(isnan(fx)){
                    DEBUGPRINT("P%d has nan %d : %d %d : %g %g %ld in xymin= %g %g with p= %g\n",
                            MYID(simpar), i, ix,iy, ibp->x,ibp->y, PINDX(ibp),xmin, ymin,
							ibp->pressure);
					exit(0);
                }

            }
            free(p);free(neighbors); free(neighwork);

        }
        free(vorocorner);
    }
	my_free(VORO_BASICCELL(simpar));
	my_free(VORORK4_TBPP(simpar));
	{
		postype TDtime;
        MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN,  MPI_COMM(simpar));
        Dtime = TDtime;
	}
	return Dtime;
}

/* ================================================================
 *  getAccVoro2D_kNN:
 *  k-NN based force computation. Reuses pre-built tree.
 *  No cell grid needed.
 * ================================================================ */
double getAccVoro2D_kNN(SimParameters *simpar,
		postype xmin, postype ymin, postype xmax, postype ymax,
		postype OrderOfAccuracy, postype Courant, postype Gamma,
		TStruct *tree, TPtlStruct *ptl, int nptl,
		int (*skipBP)(treevorork4particletype *)){
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype Dtime = 1.e10;

	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;
	postype dtold = GAS_dtold(simpar);

	float alphavis = GAS_AlphaVis(simpar);
	float betavis = GAS_BetaVis(simpar);
	float etavis = GAS_ETAVIS(simpar) * Lx/NX(simpar);
	float epsvis = GAS_EPSVIS(simpar);

	int K_START = 32;
	size_t p_size_a = TVORORK4_DDINFO(simpar)[0].n_size;
	char *bp_raw_a = (char*)VORORK4_TBP(simpar);

#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
	for(int ii=0;ii<nbp;ii++){
		int skip_this = 0;
		if(skipBP){
			treevorork4particletype *bpi_chk = (treevorork4particletype*)(bp_raw_a + ii*p_size_a);
			if(skipBP(bpi_chk)) skip_this = 1;
		}
		if(!skip_this){

		int mp = 1000;
		Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		Voro2D_point neighbors[MAX_NUM_NEAR];
		Voro2D_point neighwork[MAX_NUM_NEAR];
		memset(neighwork, 0, sizeof(neighwork));
		PosType maxr;
		int K = K_START;
		int nfound, ip;

		/* Adaptive kNN with retry (no goto/continue — Intel OpenMP safe) */
		int knn_ok = 0;
		while(!knn_ok){
			nfound = searchKNN2D(ptl+ii, K, tree, neighbors, &maxr);
			if(nfound < 3 || maxr < 1e-20) break;

			treevorork4particletype *ibp_tmp = (treevorork4particletype*)(ptl[ii].bp);
			Voro2D_point center;
			center.x = ibp_tmp->x;
			center.y = ibp_tmp->y;
			center.indx = PINDX(ibp_tmp);
			center.csound = ibp_tmp->csound;
			center.w2 = ibp_tmp->w2;

			ibp_tmp->dt = 1.e10;
			ip = Voro2D_FindVC(&center, neighbors, neighwork, nfound, vorocorner, mp, boxsize);

			/* Completeness check */
			Voro2D_Corner *vtmp = vorocorner;
			postype maxvert2 = 0;
			do {
				postype dx = vtmp->x - center.x;
				postype dy = vtmp->y - center.y;
				postype d2 = dx*dx + dy*dy;
				if(d2 > maxvert2) maxvert2 = d2;
				vtmp = vtmp->upperlink;
			} while(vtmp != vorocorner);
			if(sqrt(maxvert2) > 0.95*maxr && K < MAX_NUM_NEAR){
				K = MIN(K*2, MAX_NUM_NEAR);
			} else {
				knn_ok = 1;
			}
		}

		if(knn_ok){
		treevorork4particletype *ibp = (treevorork4particletype*)(ptl[ii].bp);

		postype ibp_vx = ibp->vx;
		postype ibp_vy = ibp->vy;
		postype ibp_csound = ibp->csound;
		postype ibp_pressure = ibp->pressure;
		postype ibp_den = ibp->den;

		Voro2D_Corner *tmp, *tmp2;
		tmp = vorocorner;
		double die, dte, dke, fx, fy;
		die = dte = dke = fx = fy = 0;
		do {
			if(tmp->upperrelated >= 0){
				treevorork4particletype *jbp = (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
				postype jbp_vx = jbp->vx;
				postype jbp_vy = jbp->vy;
				postype jbp_csound = jbp->csound;
				postype jbp_pressure = jbp->pressure;
				postype jbp_den = jbp->den;

				Voro2D_point line;
				tmp2 = tmp->upperlink;
				line.x = tmp2->x - tmp->x;
				line.y = tmp2->y - tmp->y;
				Voro2D_point dS = voro2D_norm(&line);
				postype facearea = Vec2DLength(tmp, tmp2);
				dS.x = facearea*dS.x;
				dS.y = facearea*dS.y;

				postype pi = VoroRK4_Pressure2D(
						ibp_pressure, jbp_pressure, tmp, neighwork, simpar, RT);

				Voro2D_point dr = EunhaVec2DSub(jbp, ibp);
				postype dramp = sqrt(Vec2DDotP(&dr, &dr));
				/* Skip degenerate face: particles at same position */
				if(dramp < 1e-20){
					tmp = tmp->upperlink;
					continue;
				}
				Voro2D_point er;
				er.x = dr.x/dramp;
				er.y = dr.y/dramp;

				Voro2D_point uij;
				uij.x = (jbp_vx - ibp_vx);
				uij.y = (jbp_vy - ibp_vy);

				/* Skip AV for boundary ghost neighbors — the velocity
				   difference from wall reflection is not a physical shock */
				if(PINDX(jbp) != MAX_INDEX){
					postype rvel = Vec2DDotP(&er, &uij);
					if(rvel < 0){
						postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
						postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
						postype drampScale = dramp/scaleFactor;
						postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
						postype meanden = 0.5*(ibp_den + jbp_den);
						postype meanCsound = 0.5*(ibp_csound + jbp_csound);
						pi = pi + (-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
					}
				}

				/* internal energy */
				Voro2D_point uradix_ui = get2dUpqradRk4(ibp, jbp, dtold);
				die += -pi * Vec2DDotP(&uradix_ui, &dS);

				/* total energy */
				Voro2D_point ua;
				ua.x = ibp_vx + uradix_ui.x;
				ua.y = ibp_vy + uradix_ui.y;
				dte += -pi*Vec2DDotP(&ua, &dS);

				/* kinetic energy */
				Voro2D_point ub;
				ub.x = ibp_vx;
				ub.y = ibp_vy;
				dke += -pi*Vec2DDotP(&ub, &dS);

				/* force */
				fx += -pi * dS.x;
				fy += -pi * dS.y;

				/* CFL timestep */
				Voro2D_point dv;
				dv.x = (jbp_vx - ibp_vx);
				dv.y = (jbp_vy - ibp_vy);
				postype VdotR = Vec2DDotP(&dv, &er);
				postype vsig = (jbp_csound + ibp_csound - MIN(0, VdotR));
				/* CFL floor: prevent dt→0 from particle clustering
				   or geometric proximity of ghost mirrors */
				postype dramp_cfl = fmax(dramp, 0.25*sqrt(ibp->volume));
				postype dt = 2*Courant*dramp_cfl/vsig;
				if(isnan(dt)){
					DEBUGPRINT("P%d kNN has error dt %d %ld : %g %g : %g %g : %g\n",
							MYID(simpar), ii, PINDX(ibp), dramp, vsig, jbp_csound, ibp_csound, VdotR);
					dt = 1e-10;  /* Fallback: dont crash, use tiny dt */
				}
				ibp->dt = MIN(ibp->dt, dt);
				if(dt < Dtime) Dtime = dt;
			}
			tmp = tmp->upperlink;
		} while(tmp != vorocorner);
		ibp->die = die;
		ibp->ax = fx/ibp->mass;
		ibp->ay = fy/ibp->mass;

		if(isnan(fx)){
			static int nan_warn = 0;
			if(nan_warn < 10)
				DEBUGPRINT("P%d kNN has nan %d : %g %g %ld\n",
						MYID(simpar), ii, ibp->x, ibp->y, PINDX(ibp));
			nan_warn++;
			ibp->ax = 0; ibp->ay = 0; ibp->die = 0;
		}
		} /* if(knn_ok) */
		free(vorocorner);
		} /* if(!skip_this) */
	}
	{
		postype TDtime;
		MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
		Dtime = TDtime;
	}
	return Dtime;
}

void exam2d_centroidShift(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		){
	/* Stride-aware: p_size may differ from sizeof(treevorork4particletype)
	   when stress particles are active (av_mode >= 1). */
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	int nbp = VORO_NP(simpar);
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;

	postype xmin,ymin,zmin,xmax,ymax,zmax, cellsize;
	cellsize = BASICCELL_CELLWIDTH(simpar) = HydroGridSize(simpar);
	// xmin,ymin,xmax,ymax are the boundaries of the local domain.
	postype halo_width = gfs_kepler_halo_width(cellsize);
	xmin = Xmin_HydroExam(simpar)-halo_width;
    ymin = Ymin_HydroExam(simpar)-halo_width;
    xmax = Xmax_HydroExam(simpar)+halo_width;
    ymax = Ymax_HydroExam(simpar)+halo_width;

	int mx = BASICCELL_MX(simpar) = ceil((xmax-xmin)/cellsize);
    int my = BASICCELL_MY(simpar) = ceil((ymax-ymin)/cellsize);
#ifdef USE_CUDA
	if(GAS_Kappa(simpar)>0) det2d_dpqRK4_GPU(simpar, xmin, ymin, xmax, ymax,
		paddingAllTreeParticles, mkLinkedList2D);
#else
	if(GAS_Kappa(simpar)>0 || gfs_dynw2_active) det2d_dpqRK4(simpar,paddingAllTreeParticles);
#endif
	// prepare the linked-list cells for mkLinkedList2D()  and tree findings below
    CellType *cells = (VORO_BASICCELL(simpar)= (CellType*)my_malloc(sizeof(CellType)*mx*my));
    // building the linked list with "paddingAllTreeParticles()" which pads the domain
    // with the tree voro particles defined in ../Exam/mpirks.exam2d.c.
    mkLinkedList2D(simpar, cellsize,xmin,ymin,xmax,ymax, paddingAllTreeParticles);
	// repositioning the memory space
	char *bp_raw = (char*)VORORK4_TBP(simpar);
    int i;
    int iy;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(iy=1;iy<my-1;iy++){
		int mp=2000;
		Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
		postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
		int ix;
		for(ix=1;ix<mx-1;ix++){
			int np;
			treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
			int nneigh;
			Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh);
			Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
			int i;
			for(i=0;i<np;i++){
				Voro2D_point center;
				center.x = p[i].x;
				center.y = p[i].y;
				center.indx = PINDX(p+i);
				center.w2 = p[i].w2;
				treevorork4particletype *ibp = p[i].bp;
				int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
                // in this case ax, ay are used for the centroid vector
                Voro2D_Corner centroid = Centroid2DPolygon(vorocorner);
				ibp->ax = centroid.x;
				ibp->ay = centroid.y;
			}
			free(p);free(neighbors); free(neighwork);
		}
		free(vorocorner);
	}
	my_free(VORORK4_TBPP(simpar));
	my_free(VORO_BASICCELL(simpar));
    postype Lx = SIMBOX(simpar).x.max;
    postype Ly = SIMBOX(simpar).y.max;
	float fshift = GAS_FCENTROID(simpar);
	bp_raw = (char*)VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)(bp_raw + i*p_size);
		bpi->x += fshift*bpi->ax; // move it to the centroid  with a factor of shift
		bpi->y += fshift*bpi->ay;
		bpi->x = fmod(bpi->x+Lx,Lx);
		bpi->y = fmod(bpi->y+Ly,Ly);
	}
    // migrate particles between mpi ranks
	migrateTreeVorork4Particles(simpar);
}
void exam2dUpdateVol(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		){
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	int nbp = VORO_NP(simpar);
	postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
	fprintf(stderr,"[UPDV] P%d enter np=%d boxsize=%g\n", MYID(simpar), nbp, boxsize); fflush(stderr);

	postype xmin,ymin,zmin,xmax,ymax,zmax, cellsize;
	cellsize = BASICCELL_CELLWIDTH(simpar) = HydroGridSize(simpar);
	postype halo_width = gfs_kepler_halo_width(cellsize);
	xmin = Xmin_HydroExam(simpar)-halo_width;
    ymin = Ymin_HydroExam(simpar)-halo_width;
    xmax = Xmax_HydroExam(simpar)+halo_width;
    ymax = Ymax_HydroExam(simpar)+halo_width;
	fprintf(stderr,"[UPDV] P%d cellsize=%g xrng=(%g,%g) yrng=(%g,%g) Kappa=%g\n",
		MYID(simpar), cellsize, xmin, xmax, ymin, ymax, GAS_Kappa(simpar)); fflush(stderr);
//  determine the minimum dpq for each particle by updating the w2ceil & w2
#ifdef USE_CUDA
	if(GAS_Kappa(simpar)>0){
		fprintf(stderr,"[UPDV] P%d before det2d_dpqRK4_GPU\n", MYID(simpar)); fflush(stderr);
		det2d_dpqRK4_GPU(simpar, xmin, ymin, xmax, ymax,
			paddingAllTreeParticles, mkLinkedList2D);
		fprintf(stderr,"[UPDV] P%d after det2d_dpqRK4_GPU\n", MYID(simpar)); fflush(stderr);
	}
#else
	if(GAS_Kappa(simpar)>0 || gfs_dynw2_active) det2d_dpqRK4(simpar,paddingAllTreeParticles);
#endif

	int mx = BASICCELL_MX(simpar) = ceil((xmax-xmin)/cellsize);
    int my = BASICCELL_MY(simpar) = ceil((ymax-ymin)/cellsize);
	fprintf(stderr,"[UPDV] P%d mx=%d my=%d\n", MYID(simpar), mx, my); fflush(stderr);
	// prepare the linked-list cells for mkLinkedList2D()  and tree findings below
	CellType *cells = (VORO_BASICCELL(simpar)= (CellType*)my_malloc(sizeof(CellType)*mx*my));
	fprintf(stderr,"[UPDV] P%d basiccell allocated, calling mkLinkedList2D\n", MYID(simpar)); fflush(stderr);
	// building the linked list with "paddingAllTreeParticles()" which pads the domain
	// with the tree voro particles defined in ../Exam/mpirks.exam2d.c.
	mkLinkedList2D(simpar, cellsize,xmin,ymin,xmax,ymax, paddingAllTreeParticles);
	fprintf(stderr,"[UPDV] P%d after mkLinkedList2D npad=%d\n", MYID(simpar), VORO_NPAD(simpar)); fflush(stderr);

#ifdef USE_CUDA
    const char *gpu_final = getenv("GFS_GPU_FINAL_VOLUME");
    if (GAS_GPU_ENABLED(simpar) && gpu_final && atoi(gpu_final) > 0) {
        gpu_refresh_final_volumes(simpar, mx, my, cellsize, xmin, ymin,
                                  boxsize, VoroAccuracyOrder(simpar));
    } else
#endif
    {
	int i;
	int iy;
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(iy=0;iy<my;iy++){
        int mp=1000;
        Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
        postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
        int ix;
        for(ix=0;ix<mx;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
            int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i);
                center.csound = p[i].csound;
                center.w2 = p[i].w2;
                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
				treevorork4particletype *ibp = p[i].bp;
//				ibp->volume = Area2DPolygon(vorocorner,mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);
				ibp->den = ibp->mass / ibp->volume;
			}
			free(neighwork);
			free(neighbors); 
			free(p);
		}
		free(vorocorner);
	
	}
    } /* CPU final-volume path */
	my_free(VORO_BASICCELL(simpar));

	VORO_NPAD(simpar) = 0;
	my_free(VORORK4_TBPP(simpar));
}
double exam2d_vph_rk4(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		){
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	postype xmin,ymin,xmax,ymax,OrderOfAccuracy;
	postype Courant = GAS_COURANT(simpar);
	postype Gamma = GAS_GAMMA(simpar);

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	xmin = Xmin_HydroExam(simpar)-cellsize;
	ymin = Ymin_HydroExam(simpar)-cellsize;
	xmax = Xmax_HydroExam(simpar)+cellsize;
	ymax = Ymax_HydroExam(simpar)+cellsize;

	OrderOfAccuracy = VoroAccuracyOrder(simpar);
//	DEBUGPRINT("P%d has x/y minmax= %g %g : %g %g ::: %g\n", MYID(simpar), xmin,ymin,xmax,ymax, cellsize);


    int i;
    postype Dtime,dt;
    postype Lx = SIMBOX(simpar).x.max;
    postype Ly = SIMBOX(simpar).y.max;

	for(i=0;i<VORO_NP(simpar);i++) bp[i].rk4.w2backup = bp[i].w2;
	// Runge-Kutta 4-th order time evolution of r and vr
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, 1);
    Dtime = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);

	bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){ 
		bp[i].rk4.k1x = bp[i].vx*Dtime;
        bp[i].rk4.k1y = bp[i].vy*Dtime;
        bp[i].rk4.k1vx = bp[i].ax*Dtime;
        bp[i].rk4.k1vy = bp[i].ay*Dtime;
        bp[i].rk4.k1ie = bp[i].die*Dtime;
    }
    // RK4 second
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += bp[i].rk4.k1x*0.5;
        bp[i].y += bp[i].rk4.k1y*0.5;
        bp[i].vx += bp[i].rk4.k1vx*0.5;
        bp[i].vy += bp[i].rk4.k1vy*0.5;
        bp[i].ie += bp[i].rk4.k1ie*0.5;
        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
	migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
    dt = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
        paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k2x = bp[i].vx*Dtime;
        bp[i].rk4.k2y = bp[i].vy*Dtime;
        bp[i].rk4.k2vx = bp[i].ax*Dtime;
        bp[i].rk4.k2vy = bp[i].ay*Dtime;
        bp[i].rk4.k2ie = bp[i].die*Dtime;
    }
    // RK4 third
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += (bp[i].rk4.k2x-bp[i].rk4.k1x)*0.5;
        bp[i].y += (bp[i].rk4.k2y-bp[i].rk4.k1y)*0.5;
        bp[i].vx += (bp[i].rk4.k2vx-bp[i].rk4.k1vx)*0.5;
        bp[i].vy += (bp[i].rk4.k2vy-bp[i].rk4.k1vy)*0.5;
        bp[i].ie += (bp[i].rk4.k2ie-bp[i].rk4.k1ie)*0.5;

        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
    // migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	dt = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
		paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k3x = bp[i].vx*Dtime;
        bp[i].rk4.k3y = bp[i].vy*Dtime;
        bp[i].rk4.k3vx = bp[i].ax*Dtime;
        bp[i].rk4.k3vy = bp[i].ay*Dtime;
        bp[i].rk4.k3ie = bp[i].die*Dtime;
    }
    // RK4 fourth
    for(i=0;i<VORO_NP(simpar);i++){

        bp[i].x += bp[i].rk4.k3x - bp[i].rk4.k2x*0.5;
        bp[i].y += bp[i].rk4.k3y - bp[i].rk4.k2y*0.5;
        bp[i].vx += bp[i].rk4.k3vx - bp[i].rk4.k2vx*0.5;
        bp[i].vy += bp[i].rk4.k3vy - bp[i].rk4.k2vy*0.5;
        bp[i].ie += bp[i].rk4.k3ie - bp[i].rk4.k2ie*0.5;

        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
    // migrate particles between mpi ranks
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
    dt = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
		paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k4x = bp[i].vx*Dtime;
        bp[i].rk4.k4y = bp[i].vy*Dtime;
        bp[i].rk4.k4vx = bp[i].ax*Dtime;
        bp[i].rk4.k4vy = bp[i].ay*Dtime;
        bp[i].rk4.k4ie = bp[i].die*Dtime;
    }
    // migrate particles between mpi ranks
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x -= bp[i].rk4.k3x;
        bp[i].y -= bp[i].rk4.k3y;
        bp[i].vx -= bp[i].rk4.k3vx;
        bp[i].vy -= bp[i].rk4.k3vy;
        bp[i].ie -= bp[i].rk4.k3ie;
        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
	// migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

    // to finalize ke & ie updates 
	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
    // Update position and velocity using RK4
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].x  += (bp[i].rk4.k1x +2*bp[i].rk4.k2x +2*bp[i].rk4.k3x +bp[i].rk4.k4x )/6.;
        bp[i].y  += (bp[i].rk4.k1y +2*bp[i].rk4.k2y +2*bp[i].rk4.k3y +bp[i].rk4.k4y )/6.;
        bp[i].vx += (bp[i].rk4.k1vx+2*bp[i].rk4.k2vx+2*bp[i].rk4.k3vx+bp[i].rk4.k4vx)/6.;
        bp[i].vy += (bp[i].rk4.k1vy+2*bp[i].rk4.k2vy+2*bp[i].rk4.k3vy+bp[i].rk4.k4vy)/6.;
        bp[i].ie += (bp[i].rk4.k1ie+2*bp[i].rk4.k2ie+2*bp[i].rk4.k3ie+bp[i].rk4.k4ie)/6.;

        bp[i].x = fmod(bp[i].x+Lx,Lx);
        bp[i].y = fmod(bp[i].y+Ly,Ly);
    }

    // migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);

	//centroid shift
	if(GAS_FCENTROID(simpar)>0) 
		exam2d_centroidShift(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);

	// update volume & density with one-step evolved positions 
    exam2dUpdateVol(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);

	bp = VORORK4_TBP(simpar);
	postype dmean = SIMBOX(simpar).x.max/NX(simpar);

	// split getw2forHydroParticle and pressure update because the former uses the latter.
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(GAS_Kappa(simpar) <0) { 
			bp[i].w2 = -GAS_Kappa(simpar); 
		} 
		else if (GAS_Kappa(simpar) >0){ 
			bp[i].w2hydro = getw2forHydroParticle(simpar,(bp+i),Dtime);
			applyW2Controls(simpar, bp+i, Dtime);
		}
    }
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].den = bp[i].mass/bp[i].volume;
        bp[i].pressure = bp[i].ie/bp[i].volume * (Gamma-1);
        bp[i].csound = sqrt(Gamma*bp[i].pressure/bp[i].den);
    }

    return Dtime;
}

void dumpRk4Data2D(SimParameters *simpar, int nstep, postype t, postype dt){
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int myid, nid;
	myid = MYID(simpar);
	nid = NID(simpar);
	int nx,ny;
	nx = NX(simpar);
	ny = NY(simpar);


	char outfile[190];
	sprintf(outfile,"glout.%.6d.dat",nstep);
	int i;
	int snp=0;
	FILE *wp;
	int tnp = VORO_TNP(simpar);
	for(i=0;i<nid;i++){
		if(myid ==i){
			if(myid==0){
				wp = fopen(outfile,"w"); 
				fwrite(&tnp, sizeof(int),1,wp);
			}
			else wp = fopen(outfile,"a");
			fwrite(bp, sizeof(treevorork4particletype), np, wp);
			fclose(wp);
		}
		MPI_Barrier(MPI_COMM_WORLD);
	}
	if(myid==0){
		wp = fopen(outfile,"a");
		fwrite(&t, sizeof(postype), 1, wp);
		fwrite(&nx, sizeof(int), 1, wp);
		fwrite(&ny, sizeof(int), 1, wp);
		fwrite(&(SIMBOX(simpar).x.max), sizeof(postype), 1, wp);
		fwrite(&(SIMBOX(simpar).y.max), sizeof(postype), 1, wp);
		fwrite(&GAS_AlphaVis(simpar), sizeof(float), 1, wp);
		fwrite(&GAS_BetaVis(simpar), sizeof(float), 1, wp);
		fwrite(&GAS_ETAVIS(simpar), sizeof(float), 1, wp);
		fwrite(&GAS_EPSVIS(simpar), sizeof(float), 1, wp);
		fclose(wp);
	}
	/*
	MPI_Barrier(MPI_COMM_WORLD);
	DEBUGPRINT("P%d is now exiting the dump\n", myid);
	*/
}


void readRk4Data2D(SimParameters *simpar, postype *t, postype *dt, int nstep){
	float dtold;
	char infile[190];
	sprintf(infile,"glout.%.6d.dat", nstep);
	int myid = MYID(simpar);
	if(myid ==0){
		printf("P0: is now reading starting file: %s\n", infile);
		FILE *fp = fopen(infile,"r");
		int np;
		fread(&np, sizeof(int), 1, fp);
		VORO_TNP(simpar) = VORO_NP(simpar) = np;
		VORORK4_TBP(simpar) = (treevorork4particletype*)my_malloc(sizeof(treevorork4particletype)*np);
		fread(VORORK4_TBP(simpar),sizeof(treevorork4particletype), np,fp);
		fread(t,sizeof(postype), 1,fp);
		fread(dt,sizeof(postype), 1,fp);
		fread(&GAS_dtold(simpar),sizeof(float), 1,fp);
		fclose(fp);
	}
	else {
		VORO_NP(simpar) = 0;
		VORORK4_TBP(simpar) = (treevorork4particletype*)my_malloc(sizeof(treevorork4particletype)*100);;

	}
	DEBUGPRINT("P%d: after reading iput data\n", myid);
	migrateTreeVorork4Particles(simpar);
	MPI_Bcast(t, 1, MPI_POSTYPE,0, MPI_COMM(simpar));
	MPI_Bcast(dt, 1, MPI_POSTYPE,0, MPI_COMM(simpar));
	MPI_Bcast(&GAS_dtold(simpar), 1, MPI_FLOAT,0, MPI_COMM(simpar));
	MPI_Barrier(MPI_COMM(simpar));
	BASICCELL_CELLWIDTH(simpar) = HydroGridSize(simpar);
}

double exam2d_vph(SimParameters *simpar, 
		double (*measureW2Exam2D)(SimParameters *, double, double, double),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		)
{
    postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
    treevorork4particletype *bp = VORORK4_TBP(simpar);
    int nbp = VORO_NP(simpar);
    int isave = -1;
    postype Dtime = 1.e10;
    postype Courant = GAS_COURANT(simpar);
    postype cellsize;


    postype Lx = SIMBOX(simpar).x.max;
    postype Ly = SIMBOX(simpar).y.max;
    postype xmin,ymin,zmin,xmax,ymax,zmax, pwidth;
    pwidth = BASICCELL_CELLWIDTH(simpar) = cellsize = HydroGridSize(simpar);
    xmin = Xmin_HydroExam(simpar)-pwidth;
    ymin = Ymin_HydroExam(simpar)-pwidth;
    xmax = Xmax_HydroExam(simpar)+pwidth;
    ymax = Ymax_HydroExam(simpar)+pwidth;

    postype dtold = GAS_dtold(simpar);

//  DEBUGPRINT("P%d has dtold = %g\n", MYID(simpar), dtold);

    int mx = BASICCELL_MX(simpar) = ceil((xmax-xmin)/cellsize);
    int my = BASICCELL_MY(simpar) = ceil((ymax-ymin)/cellsize);

    // prepare the linked-list cells for mkLinkedList2D()  and tree findings below
    CellType *cells = (VORO_BASICCELL(simpar)= (CellType*)my_malloc(sizeof(CellType)*mx*my));
    // building the linked list with "paddingTreeVorork4Particles()" which pads the domain
    // with the tree voro particles defined in ../Exam/mpirks.exam2d.c.
    mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingTreeVorork4Particles);

    postype Gamma = GAS_GAMMA(simpar);

    float alphavis = GAS_AlphaVis(simpar);
    float betavis = GAS_BetaVis(simpar);
    float etavis = GAS_ETAVIS(simpar) * Lx/NX(simpar);
    float epsvis = GAS_EPSVIS(simpar);


//  DEBUGPRINT("P%d has viscosity parameters %g %g\n", MYID(simpar),alphavis, betavis);


    int iy;
#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
    for(iy=1;iy<my-1;iy++){
        int mp=2000;
        Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
        postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
        int ix;
        for(ix=1;ix<mx-1;ix++){
            int np;
            treevorork4particletype *p = findCellRk4BP2D(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = searchCellRk4Neighbors2D(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
            int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i);
                center.csound = p[i].csound;
                center.w2 = p[i].w2;

                treevorork4particletype *ibp = p[i].bp;
                ibp->dt = 1.e10; // initialization of dt
                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//                ibp->volume = Area2DPolygon(vorocorner, mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);
                /* These are to use register */
                postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
                ibp_vx = ibp->vx;
                ibp_vy = ibp->vy;
                ibp_csound = ibp->csound;
                ibp_pressure = ibp->pressure;
                ibp_den = ibp->den;


                Voro2D_Corner *tmp,*tmp2;
                tmp = vorocorner;
                int j;
                double die, dte,dke,fx,fy;
                die = dte = dke = fx = fy = 0;
                do {
                    if(tmp->upperrelated >=0){
                        /* These are to use register */
                        treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
                        postype jbp_vx = jbp->vx;
                        postype jbp_vy = jbp->vy;
                        postype jbp_csound = jbp->csound;
//                        postype jbp_pressure = jbp->pressure;
						postype jbp_pressure = getNeighborPressure(jbp,ibp);

                        postype jbp_den = jbp->den;

                        Voro2D_point line;
                        tmp2 = tmp->upperlink;
                        line.x = tmp2->x - tmp->x;
                        line.y = tmp2->y - tmp->y;
                        Voro2D_point dS = voro2D_norm(&line);
                        postype facearea = Vec2DLength(tmp,tmp2);
                        dS.x = facearea*dS.x;
                        dS.y = facearea*dS.y;

                        postype pi = VoroRK4_Pressure2D(
                                ibp_pressure,jbp_pressure, tmp, neighwork, simpar,RT);

                        Voro2D_point uij,ua,ub;
                        uij.x = (jbp_vx - ibp_vx); 
                        uij.y = (jbp_vy - ibp_vy);

                        Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

                        postype dramp = sqrt(Vec2DDotP(&dr, &dr));
                        Voro2D_point er;
                        er.x = dr.x/dramp;
                        er.y = dr.y/dramp;


                        postype rvel = Vec2DDotP(&er, &uij);
                        postype mu, meanden, meanCsound;
                        if(rvel<0){
							postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
							postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
							postype drampScale = dramp/scaleFactor;
                            mu = rvel /* Voronoi-AV-reform: no length regularization */;
                            meanden = 0.5*(ibp_den + jbp_den);
                            meanCsound = 0.5*(ibp_csound + jbp_csound);
                            pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
                        }

                        /* for the internal energy */
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);
						die += -pi * Vec2DDotP(&uradix_ui,&dS);

                        /* for the total energy */
                        ua.x = ibp_vx + uradix_ui.x;
                        ua.y = ibp_vy + uradix_ui.y;
                        dte += -pi*Vec2DDotP(&ua, &dS);

                        /* for the kinetic energy */
                        ub.x = ibp_vx;
                        ub.y = ibp_vy;
                        dke += -pi*Vec2DDotP(&ub, &dS);

                        /* for the force */
                        fx += -pi * dS.x;
                        fy += -pi * dS.y;

                        Voro2D_point dv;
                        dv.x = (jbp_vx - ibp_vx);
                        dv.y = (jbp_vy - ibp_vy);

                        postype VdotR = Vec2DDotP(&dv,&er);
                        postype vsig = (jbp_csound + ibp_csound - MIN(0, VdotR));
                        postype dramp_cfl = fmax(dramp, 0.25*sqrt(ibp->volume));
                        postype dt = 2*Courant*dramp_cfl/vsig;
                        if(isnan(dt)){
                            DEBUGPRINT("P%d has error dt %d %ld : %g %g : %g %g : %g : dv.xy= %g %g\n",
                                    MYID(simpar), i, PINDX(p+i), dramp, vsig,jbp_csound, ibp_csound, VdotR, dv.x, dv.y);
                            dt = 1e-10;
                        }
                        ibp->dt = MIN(ibp->dt,dt);
                        if(dt < Dtime){
                            Dtime = dt;
                            // isave = id;
                        }
                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
                ibp->die = die;
				/*
                ibp->dte = dte;
                ibp->dke = dke;
				*/
                ibp->ax = fx/ibp->mass;
                ibp->ay = fy/ibp->mass;
                if(isnan(fx)){
                    DEBUGPRINT("P%d has nan %d : %d %d : %g %g %ld in xymin= %g %g\n",
                            MYID(simpar), i, ix,iy, ibp->x,ibp->y, PINDX(ibp),xmin, ymin);
                }

            }
            free(p);free(neighbors); free(neighwork);

        }
        free(vorocorner);
    }
    my_free(VORORK4_TBPP(simpar));

//  DEBUGPRINT("P%d is exiting here\n", MYID(simpar)); exit(9);

    postype TDtime;
    MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN, MPI_COMM(simpar));
    Dtime = TDtime;

    int i;
    postype dmax=0;
//  postype eps2 = KH_EPS(simpar)*KH_EPS(simpar);
#ifdef _OPENMP
#pragma omp parallel for reduction(max: dmax)
#endif
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].vx += bp[i].ax *Dtime;
        bp[i].vy += bp[i].ay *Dtime;
        bp[i].x += bp[i].vx *Dtime;
        bp[i].y += bp[i].vy *Dtime;
        dmax = MAX(dmax, fabs(bp[i].ay));
        bp[i].x = fmod(bp[i].x+Lx,Lx);
        bp[i].y = fmod(bp[i].y+Ly,Ly);
        bp[i].w2old = bp[i].w2;
    }
    // migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);
    if(0){
        postype xmin,ymin,xmax,ymax;
        xmin = ymin = 1.e20;
        xmax = ymax =-1.e20;
        for(i=0;i<VORO_NP(simpar);i++){
            xmin = MIN(xmin, bp[i].x);
            ymin = MIN(ymin, bp[i].y);
            xmax = MAX(xmax, bp[i].x);
            ymax = MAX(ymax, bp[i].y);
        }
    }

// This is for centroid shift.
	if(GAS_FCENTROID(simpar) > 0 ){
	    if(GAS_Kappa(simpar)>0) det2d_dpqRK4(simpar,paddingTreeVorork4Particles);
    // Update the linked list 
		mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingTreeVorork4Particles);

    // repositioning the memory space 
	    bp = VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for 
#endif
	    for(iy=1;iy<my-1;iy++){ 
			int mp=2000; 
			Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp); 
			postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a; 
			int ix; 
			for(ix=1;ix<mx-1;ix++){ 
				int np; 
				treevorork4particletype *p = findCellRk4BP2D(simpar,ix,iy,&np); 
				int nneigh; 
				Voro2D_point *neighbors = searchCellRk4Neighbors2D(simpar,ix,iy,&nneigh); 
				Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh); 
				int i; 
				for(i=0;i<np;i++){ 
					Voro2D_point center; 
					center.x = p[i].x; 
					center.y = p[i].y; 
					center.indx = PINDX(p+i); 
					center.w2 = p[i].w2; 
					
					treevorork4particletype *ibp = p[i].bp; 
					int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
					// in this case ax, ay are used for the centroid vector
					Voro2D_Corner centroid = Centroid2DPolygon(vorocorner);
					ibp->ax = centroid.x;
					ibp->ay = centroid.y; 
				} 
				free(p);free(neighbors); free(neighwork); 
			} 
			free(vorocorner); 
		} 
		my_free(VORORK4_TBPP(simpar));
		float fshift = GAS_FCENTROID(simpar);
#ifdef _OPENMP
#pragma omp parallel for 
#endif
	    for(i=0;i<VORO_NP(simpar);i++){ 
			bp[i].x += fshift*bp[i].ax; // move it to the centroid  with a factor of shift
			bp[i].y += fshift*bp[i].ay; 
        	bp[i].x = fmod(bp[i].x+Lx,Lx);
	        bp[i].y = fmod(bp[i].y+Ly,Ly);
		} 
		// migrate particles between mpi ranks 
		migrateTreeVorork4Particles(simpar);
	}
//
//
	if(GAS_Kappa(simpar)>0) det2d_dpqRK4(simpar,paddingTreeVorork4Particles);
    // Update the linked list
    mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingTreeVorork4Particles);


    // repositioning the memory space
    bp = VORORK4_TBP(simpar);



#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(iy=1;iy<my-1;iy++){
        int mp=2000;
        Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
        postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
        int ix;
        for(ix=1;ix<mx-1;ix++){
            int np;
            treevorork4particletype *p = findCellRk4BP2D(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = searchCellRk4Neighbors2D(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
            int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i);
                center.w2 = p[i].w2;

                treevorork4particletype *ibp = p[i].bp;
                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//              ibp->w2 = ibp->w2ceil = center.w2ceil;
                // These are to use register 
                postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
                ibp_vx = ibp->vx;
                ibp_vy = ibp->vy;
                ibp_csound = ibp->csound;
                ibp_pressure = ibp->pressure;
                ibp_den = ibp->den;

//                ibp->volume = Area2DPolygon(vorocorner, mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);




                Voro2D_Corner *tmp,*tmp2;
                tmp = vorocorner;
                int j;
//                double die, dte,dke,fx,fy;
//               die = dte = dke = fx = fy = 0;
				double die, cx,cy;
				die = cx = cy = 0;
                do {
                    if(tmp->upperrelated >=0){
                        // These are to use register 
                        treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
                        postype jbp_vx = jbp->vx;
                        postype jbp_vy = jbp->vy;
                        postype jbp_csound = jbp->csound;
//                        postype jbp_pressure = jbp->pressure;
						postype jbp_pressure = getNeighborPressure(jbp,ibp);
                        postype jbp_den = jbp->den;

                        Voro2D_point line;
                        tmp2 = tmp->upperlink;
                        line.x = tmp2->x - tmp->x;
                        line.y = tmp2->y - tmp->y;
                        Voro2D_point dS = voro2D_norm(&line);
                        postype facearea = Vec2DLength(tmp,tmp2);
                        dS.x = facearea*dS.x;
                        dS.y = facearea*dS.y;
//                      postype pi = Half*(jbp_pressure + ibp_pressure);
                        postype pi = VoroRK4_Pressure2D(
                                ibp_pressure,jbp_pressure, tmp, neighwork, simpar,RT);

                        Voro2D_point uij,ua,ub;
                        uij.x = (jbp_vx - ibp_vx);
                        uij.y = (jbp_vy - ibp_vy);

                        Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

                        postype dramp = sqrt(Vec2DDotP(&dr, &dr));
                        Voro2D_point er;
                        er.x = dr.x/dramp;
                        er.y = dr.y/dramp;


                        postype rvel = Vec2DDotP(&er, &uij);
                        if(rvel<0){
							 postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
							 postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
							 postype drampScale = dramp/scaleFactor;
                             postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
                             postype meanden = 0.5*(ibp_den + jbp_den);
                             postype meanCsound = 0.5*(ibp_csound + jbp_csound);
                             pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
                        }

                        // for the internal energy
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);
						die += -pi * Vec2DDotP(&uradix_ui,&dS);

                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
                ibp->die = die;
//                ibp->ax = fx/ibp->mass;
//                ibp->ay = fy/ibp->mass;
            }
            free(p);free(neighbors); free(neighwork);
        }
        free(vorocorner);
    }
    my_free(VORORK4_TBPP(simpar));
    my_free(VORO_BASICCELL(simpar));

    // update the w2ceil
    postype dmean = SIMBOX(simpar).x.max/NX(simpar);

//  DEBUGPRINT("P%d is now updating the internal energy\n", MYID(simpar));
	// split getw2forHydroParticle and pressure update because the former uses the latter.
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
        if(GAS_Kappa(simpar) <0) {
            bp[i].w2 = -GAS_Kappa(simpar);
        }
        else if (GAS_Kappa(simpar) >0){
          	bp[i].w2hydro = getw2forHydroParticle(simpar,(bp+i),Dtime);
            applyW2Controls(simpar, bp+i, Dtime);
        }
    }
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].ie += bp[i].die * Dtime;
        bp[i].den  = bp[i].mass/bp[i].volume;
        bp[i].pressure = bp[i].ie / bp[i].volume * (Gamma-1);
        bp[i].csound = sqrt(Gamma*bp[i].pressure/bp[i].den);
    }
    MPI_Barrier(MPI_COMM_WORLD);
    return Dtime;
}
//
//
//
double exam2d_vph_int_rt(SimParameters *simpar, 
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		) {
    postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
    treevorork4particletype *bp = VORORK4_TBP(simpar);
    int nbp = VORO_NP(simpar);
    int isave = -1;
    postype Dtime = 1.e10;
    postype Courant = GAS_COURANT(simpar);
    postype cellsize;


    postype Lx = SIMBOX(simpar).x.max;
    postype Ly = SIMBOX(simpar).y.max;
    postype xmin,ymin,zmin,xmax,ymax,zmax, pwidth;
    pwidth = BASICCELL_CELLWIDTH(simpar) = cellsize = HydroGridSize(simpar);
    xmin = Xmin_HydroExam(simpar)-pwidth;
    ymin = Ymin_HydroExam(simpar)-pwidth;
    xmax = Xmax_HydroExam(simpar)+pwidth;
    ymax = Ymax_HydroExam(simpar)+pwidth;

    postype dtold = GAS_dtold(simpar);

//  DEBUGPRINT("P%d has dtold = %g\n", MYID(simpar), dtold);

    int mx = BASICCELL_MX(simpar) = ceil((xmax-xmin)/cellsize);
    int my = BASICCELL_MY(simpar) = ceil((ymax-ymin)/cellsize);

    // prepare the linked-list cells for mkLinkedList2D()  and tree findings below
    CellType *cells = (VORO_BASICCELL(simpar)= (CellType*)my_malloc(sizeof(CellType)*mx*my));
    // building the linked list with "paddingAllTreeParticles()" which pads the domain
    // with the tree voro particles defined in ../Exam/mpirks.exam2d.c.
    mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingAllTreeParticles);

    postype Gamma = GAS_GAMMA(simpar);

    float alphavis = GAS_AlphaVis(simpar);
    float betavis = GAS_BetaVis(simpar);
    float etavis = GAS_ETAVIS(simpar) * Lx/NX(simpar);
    float epsvis = GAS_EPSVIS(simpar);


//  DEBUGPRINT("P%d has viscosity parameters %g %g\n", MYID(simpar),alphavis, betavis);


    int iy;
#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
    for(iy=1;iy<my-1;iy++){
        int mp=2000;
        Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
        postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
        int ix;
        for(ix=1;ix<mx-1;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
            int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i);
                center.csound = p[i].csound;
                center.w2 = p[i].w2;

                treevorork4particletype *ibp = p[i].bp;
                ibp->dt = 1.e10; // initialization of dt
                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//                ibp->volume = Area2DPolygon(vorocorner, mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);
                // These are to use register 
                postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
                ibp_vx = ibp->vx;
                ibp_vy = ibp->vy;
                ibp_csound = ibp->csound;
                ibp_pressure = ibp->pressure;
                ibp_den = ibp->den;


                Voro2D_Corner *tmp,*tmp2;
                tmp = vorocorner;
                int j;
                double die, dte,dke,fx,fy;
                die = dte = dke = fx = fy = 0;
                do {
                    if(tmp->upperrelated >=0){
                        // These are to use register 
                        treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
                        postype jbp_vx = jbp->vx;
                        postype jbp_vy = jbp->vy;
                        postype jbp_csound = jbp->csound;
                        postype jbp_pressure = jbp->pressure; // for RT, the wall particle doesnot mirror the pressure
//						postype jbp_pressure = getNeighborPressure(jbp,ibp);
                        postype jbp_den = jbp->den;

                        Voro2D_point line;
                        tmp2 = tmp->upperlink;
                        line.x = tmp2->x - tmp->x;
                        line.y = tmp2->y - tmp->y;
                        Voro2D_point dS = voro2D_norm(&line);
                        postype facearea = Vec2DLength(tmp,tmp2);
                        dS.x = facearea*dS.x;
                        dS.y = facearea*dS.y;

                        postype pi = VoroRK4_Pressure2D(
                                ibp_pressure,jbp_pressure, tmp, neighwork, simpar,RT);

                        Voro2D_point uij,ua,ub;
                        uij.x = (jbp_vx - ibp_vx); 
                        uij.y = (jbp_vy - ibp_vy);

                        Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

                        postype dramp = sqrt(Vec2DDotP(&dr, &dr));
                        Voro2D_point er;
                        er.x = dr.x/dramp;
                        er.y = dr.y/dramp;


                        postype rvel = Vec2DDotP(&er, &uij);
                        postype mu, meanden, meanCsound;
                        if(rvel<0){ 
							postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
							postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
							postype drampScale = dramp/scaleFactor;
                            mu = rvel /* Voronoi-AV-reform: no length regularization */;
                            meanden = 0.5*(ibp_den + jbp_den);
                            meanCsound = 0.5*(ibp_csound + jbp_csound);
                            pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
                        }

                        // for the internal energy
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);
						die += -pi * Vec2DDotP(&uradix_ui,&dS);

                        // for the total energy
                        ua.x = ibp_vx + uradix_ui.x;
                        ua.y = ibp_vy + uradix_ui.y;
                        dte += -pi*Vec2DDotP(&ua, &dS);

                        // for the kinetic energy 
                        ub.x = ibp_vx;
                        ub.y = ibp_vy;
                        dke += -pi*Vec2DDotP(&ub, &dS);

                        // for the force 
                        fx += -pi * dS.x;
                        fy += -pi * dS.y;

                        Voro2D_point dv;
                        dv.x = (jbp_vx - ibp_vx);
                        dv.y = (jbp_vy - ibp_vy);

                        postype VdotR = Vec2DDotP(&dv,&er);
                        postype vsig = (jbp_csound + ibp_csound - MIN(0, VdotR));
                        postype dramp_cfl = fmax(dramp, 0.25*sqrt(ibp->volume));
                        postype dt = 2*Courant*dramp_cfl/vsig;
                        if(isnan(dt)){
                            DEBUGPRINT("P%d has error dt %d %ld : %g %g : %g %g : %g : dv.xy= %g %g\n",
                                    MYID(simpar), i, PINDX(p+i), dramp, vsig,jbp_csound, ibp_csound, VdotR, dv.x, dv.y);
                            dt = 1e-10;
                        }
                        ibp->dt = MIN(ibp->dt,dt);
                        if(dt < Dtime){
                            Dtime = dt;
                            // isave = id;
                        }
                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
                ibp->die = die;
				/*
                ibp->dte = dte;
                ibp->dke = dke;
				*/
                ibp->ax = fx/ibp->mass;
                ibp->ay = fy/ibp->mass;
                if(isnan(fx)){
                    DEBUGPRINT("P%d has nan %d : %d %d : %g %g %ld in xymin= %g %g\n",
                            MYID(simpar), i, ix,iy, ibp->x,ibp->y, PINDX(ibp),xmin, ymin);
                }

            }
            free(p);free(neighbors); free(neighwork);

        }
        free(vorocorner);
    }
    my_free(VORORK4_TBPP(simpar));

//  DEBUGPRINT("P%d is exiting here\n", MYID(simpar)); exit(9);

    postype TDtime;
    MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN,  MPI_COMM(simpar));
    Dtime = TDtime;

    int i;
    postype dmax=0;
//  postype eps2 = KH_EPS(simpar)*KH_EPS(simpar);
#ifdef _OPENMP
#pragma omp parallel for reduction(max: dmax)
#endif
    for(i=0;i<VORO_NP(simpar);i++){
//		if(bp[i].y >=0.1*Ly && bp[i].y < 0.9*Ly)
		if(targetBP(bp+i, Lx, Ly))
		{
			bp[i].ax += GAS_ACCX(simpar);
			bp[i].ay += GAS_ACCY(simpar);
	        bp[i].vx += bp[i].ax *Dtime; 
			bp[i].vy += bp[i].ay *Dtime; 
			bp[i].x += bp[i].vx *Dtime; 
			bp[i].y += bp[i].vy *Dtime; 
			dmax = MAX(dmax, fabs(bp[i].ay)); 
			bp[i].x = fmod(bp[i].x+Lx,Lx); 
			bp[i].y = fmod(bp[i].y+Ly,Ly); 
			bp[i].w2old = bp[i].w2;
		}
		else {
			bp[i].vx = bp[i].vy = bp[i].ax = bp[i].ay = 0;
		}
    }
    // migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);

// This is for centroid shift.
	if(GAS_FCENTROID(simpar) > 0 ){
	    if(GAS_Kappa(simpar)>0) det2d_dpqRK4(simpar,paddingAllTreeParticles);
    // Update the linked list 
		mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingAllTreeParticles);

    // repositioning the memory space 
	    bp = VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for 
#endif
	    for(iy=1;iy<my-1;iy++){ 
			int mp=2000; 
			Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp); 
			postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a; 
			int ix; 
			for(ix=1;ix<mx-1;ix++){ 
				int np; 
				treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np); 
				int nneigh; 
				Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh); 
				Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh); 
				int i; 
				for(i=0;i<np;i++){ 
					Voro2D_point center; 
					center.x = p[i].x; 
					center.y = p[i].y; 
					center.indx = PINDX(p+i); 
					center.w2 = p[i].w2; 
					
					treevorork4particletype *ibp = p[i].bp; 
					int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
					// in this case ax, ay are used for the centroid vector
					Voro2D_Corner centroid = Centroid2DPolygon(vorocorner);
					ibp->ax = centroid.x;
					ibp->ay = centroid.y; 
				} 
				free(p);free(neighbors); free(neighwork); 
			} 
			free(vorocorner); 
		} 
		my_free(VORORK4_TBPP(simpar));
		float fshift = GAS_FCENTROID(simpar);
#ifdef _OPENMP
#pragma omp parallel for 
#endif
	    for(i=0;i<VORO_NP(simpar);i++){ 
//			if(bp[i].y >=0.1*Ly && bp[i].y < 0.9*Ly)
			if(targetBP(bp+i, Lx, Ly))
			{
				bp[i].x += fshift*bp[i].ax; // move it to the centroid  with a factor of shift
				bp[i].y += fshift*bp[i].ay; 
   		     	bp[i].x = fmod(bp[i].x+Lx,Lx);
		        bp[i].y = fmod(bp[i].y+Ly,Ly);
			}
		} 
		// migrate particles between mpi ranks 
		migrateTreeVorork4Particles(simpar);
	}
//
//
	if(GAS_Kappa(simpar)>0) det2d_dpqRK4(simpar,paddingAllTreeParticles);
    // Update the linked list
    mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingAllTreeParticles);


    // repositioning the memory space
    bp = VORORK4_TBP(simpar);



#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(iy=1;iy<my-1;iy++){
        int mp=2000;
        Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
        postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
        int ix;
        for(ix=1;ix<mx-1;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
            int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i);
                center.w2 = p[i].w2;

                treevorork4particletype *ibp = p[i].bp;
                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//              ibp->w2 = ibp->w2ceil = center.w2ceil;
                // These are to use register 
                postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
                ibp_vx = ibp->vx;
                ibp_vy = ibp->vy;
                ibp_csound = ibp->csound;
                ibp_pressure = ibp->pressure;
                ibp_den = ibp->den;

//                ibp->volume = Area2DPolygon(vorocorner, mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);




                Voro2D_Corner *tmp,*tmp2;
                tmp = vorocorner;
                int j;
//                double die, dte,dke,fx,fy;
//               die = dte = dke = fx = fy = 0;
				double die, cx,cy;
				die = cx = cy = 0;
                do {
                    if(tmp->upperrelated >=0){
                        // These are to use register 
                        treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
                        postype jbp_vx = jbp->vx;
                        postype jbp_vy = jbp->vy;
                        postype jbp_csound = jbp->csound;
                        postype jbp_pressure = jbp->pressure; // for RT, the wall particle doesnot mirror the pressure
//						postype jbp_pressure = getNeighborPressure(jbp,ibp);
                        postype jbp_den = jbp->den;

                        Voro2D_point line;
                        tmp2 = tmp->upperlink;
                        line.x = tmp2->x - tmp->x;
                        line.y = tmp2->y - tmp->y;
                        Voro2D_point dS = voro2D_norm(&line);
                        postype facearea = Vec2DLength(tmp,tmp2);
                        dS.x = facearea*dS.x;
                        dS.y = facearea*dS.y;
//                      postype pi = Half*(jbp_pressure + ibp_pressure);
                        postype pi = VoroRK4_Pressure2D(
                                ibp_pressure,jbp_pressure, tmp, neighwork, simpar,RT);

                        Voro2D_point uij,ua,ub;
                        uij.x = (jbp_vx - ibp_vx);
                        uij.y = (jbp_vy - ibp_vy);

                        Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

                        postype dramp = sqrt(Vec2DDotP(&dr, &dr));
                        Voro2D_point er;
                        er.x = dr.x/dramp;
                        er.y = dr.y/dramp;


                        postype rvel = Vec2DDotP(&er, &uij);
                        if(rvel<0){
							 postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
							 postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
							 postype drampScale = dramp/scaleFactor;
                             postype mu = rvel /* Voronoi-AV-reform: no length regularization */;
                             postype meanden = 0.5*(ibp_den + jbp_den);
                             postype meanCsound = 0.5*(ibp_csound + jbp_csound);
                             pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
                        }

                        // for the internal energy
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);
						die += -pi * Vec2DDotP(&uradix_ui,&dS);

                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
                ibp->die = die;
//                ibp->ax = fx/ibp->mass;
//                ibp->ay = fy/ibp->mass;
            }
            free(p);free(neighbors); free(neighwork);
        }
        free(vorocorner);
    }
    my_free(VORORK4_TBPP(simpar));
    my_free(VORO_BASICCELL(simpar));

    // update the w2ceil
    postype dmean = SIMBOX(simpar).x.max/NX(simpar);
//  DEBUGPRINT("P%d is now updating the internal energy\n", MYID(simpar));
	// split getw2forHydroParticle and pressure update because the former uses the latter.
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly))
		{
			if(GAS_Kappa(simpar) <0) { 
				bp[i].w2 = -GAS_Kappa(simpar); 
			} 
			else if (GAS_Kappa(simpar) >0){ 
          		bp[i].w2hydro = getw2forHydroParticle(simpar,(bp+i),Dtime);
				applyW2Controls(simpar, bp+i, Dtime);
			} 
		}
	}
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly))
		{
	        bp[i].ie += bp[i].die * Dtime; 
			bp[i].den  = bp[i].mass/bp[i].volume; 
			bp[i].pressure = bp[i].ie / bp[i].volume * (Gamma-1); 
			bp[i].csound = sqrt(Gamma*bp[i].pressure/bp[i].den); 
			if(bp[i].volume ==0) 
				DEBUGPRINT("P%d has wrong volume at i= %d with den= %g at xy= %g %g\n", MYID(simpar), 
						i,bp[i].den, bp[i].x, bp[i].y); 
			if(isnan(bp[i].csound)){ 
				DEBUGPRINT("P%d has nan at the sound speed = %d with" 
						"id= %ld: pressure= %g den= %g Delta IE=%g dIE= %g Dt= %g\n", 
						MYID(simpar), i,PINDX(bp+i), bp[i].pressure, bp[i].den, bp[i].ie,bp[i].die,Dtime); 
				exit(9);
			}
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);
    return Dtime;
}
double exam2d_vph_int(SimParameters *simpar, 
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		) {
    postype boxsize = BOXSIZE(simpar)/NX(simpar)*5;
    treevorork4particletype *bp = VORORK4_TBP(simpar);
    int nbp = VORO_NP(simpar);
    int isave = -1;
    postype Dtime = 1.e10;
    postype Courant = GAS_COURANT(simpar);
    postype cellsize;


    postype Lx = SIMBOX(simpar).x.max;
    postype Ly = SIMBOX(simpar).y.max;
    postype xmin,ymin,zmin,xmax,ymax,zmax, pwidth;
    pwidth = BASICCELL_CELLWIDTH(simpar) = cellsize = HydroGridSize(simpar);
    xmin = Xmin_HydroExam(simpar)-pwidth;
    ymin = Ymin_HydroExam(simpar)-pwidth;
    xmax = Xmax_HydroExam(simpar)+pwidth;
    ymax = Ymax_HydroExam(simpar)+pwidth;

    postype dtold = GAS_dtold(simpar);

//  DEBUGPRINT("P%d has dtold = %g\n", MYID(simpar), dtold);

    int mx = BASICCELL_MX(simpar) = ceil((xmax-xmin)/cellsize);
    int my = BASICCELL_MY(simpar) = ceil((ymax-ymin)/cellsize);

    // prepare the linked-list cells for mkLinkedList2D()  and tree findings below
    CellType *cells = (VORO_BASICCELL(simpar)= (CellType*)my_malloc(sizeof(CellType)*mx*my));
    // building the linked list with "paddingAllTreeParticles()" which pads the domain
    // with the tree voro particles defined in ../Exam/mpirks.exam2d.c.
    mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingAllTreeParticles);

    postype Gamma = GAS_GAMMA(simpar);

    float alphavis = GAS_AlphaVis(simpar);
    float betavis = GAS_BetaVis(simpar);
    float etavis = GAS_ETAVIS(simpar) * Lx/NX(simpar);
    float epsvis = GAS_EPSVIS(simpar);


//  DEBUGPRINT("P%d has viscosity parameters %g %g\n", MYID(simpar),alphavis, betavis);


    int iy;
#ifdef _OPENMP
#pragma omp parallel for reduction(min:Dtime)
#endif
    for(iy=1;iy<my-1;iy++){
        int mp=2000;
        Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
        postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
        int ix;
        for(ix=1;ix<mx-1;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
            int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i);
                center.csound = p[i].csound;
                center.w2 = p[i].w2;

                treevorork4particletype *ibp = p[i].bp;
                ibp->dt = 1.e10; // initialization of dt
                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//                ibp->volume = Area2DPolygon(vorocorner, mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);
                // These are to use register 
                postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
                ibp_vx = ibp->vx;
                ibp_vy = ibp->vy;
                ibp_csound = ibp->csound;
                ibp_pressure = ibp->pressure;
                ibp_den = ibp->den;


                Voro2D_Corner *tmp,*tmp2;
                tmp = vorocorner;
                int j;
                double die, dte,dke,fx,fy;
                die = dte = dke = fx = fy = 0;
                do {
                    if(tmp->upperrelated >=0){
                        // These are to use register 
                        treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
                        postype jbp_vx = jbp->vx;
                        postype jbp_vy = jbp->vy;
                        postype jbp_csound = jbp->csound;
//                        postype jbp_pressure = jbp->pressure;
						postype jbp_pressure = getNeighborPressure(jbp,ibp);
                        postype jbp_den = jbp->den;

                        Voro2D_point line;
                        tmp2 = tmp->upperlink;
                        line.x = tmp2->x - tmp->x;
                        line.y = tmp2->y - tmp->y;
                        Voro2D_point dS = voro2D_norm(&line);
                        postype facearea = Vec2DLength(tmp,tmp2);
                        dS.x = facearea*dS.x;
                        dS.y = facearea*dS.y;

                        postype pi = VoroRK4_Pressure2D(
                                ibp_pressure,jbp_pressure, tmp, neighwork, simpar,RT);

                        Voro2D_point uij,ua,ub;
                        //
                        uij.x = (jbp_vx - ibp_vx); 
                        uij.y = (jbp_vy - ibp_vy);

                        Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

                        postype dramp = sqrt(Vec2DDotP(&dr, &dr));
                        Voro2D_point er;
                        er.x = dr.x/dramp;
                        er.y = dr.y/dramp;


                        postype rvel = Vec2DDotP(&er, &uij);
                        postype mu, meanden, meanCsound;
                        if(rvel<0){ 
							postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
							postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
							postype drampScale = dramp/scaleFactor;
                            mu = rvel /* Voronoi-AV-reform: no length regularization */;
                            meanden = 0.5*(ibp_den + jbp_den);
                            meanCsound = 0.5*(ibp_csound + jbp_csound);
                            pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
                        }

                        // for the internal energy
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);
						die += -pi * Vec2DDotP(&uradix_ui,&dS);

                        // for the total energy
                        ua.x = ibp_vx + uradix_ui.x;
                        ua.y = ibp_vy + uradix_ui.y;
                        dte += -pi*Vec2DDotP(&ua, &dS);

                        // for the kinetic energy 
                        ub.x = ibp_vx;
                        ub.y = ibp_vy;
                        dke += -pi*Vec2DDotP(&ub, &dS);

                        // for the force 
                        fx += -pi * dS.x;
                        fy += -pi * dS.y;

                        Voro2D_point dv;
                        dv.x = (jbp_vx - ibp_vx);
                        dv.y = (jbp_vy - ibp_vy);

                        postype VdotR = Vec2DDotP(&dv,&er);
                        postype vsig = (jbp_csound + ibp_csound - MIN(0, VdotR));
                        postype dramp_cfl = fmax(dramp, 0.25*sqrt(ibp->volume));
                        postype dt = 2*Courant*dramp_cfl/vsig;
                        if(isnan(dt)){
                            DEBUGPRINT("P%d has error dt %d %ld : %g %g : %g %g : %g : dv.xy= %g %g\n",
                                    MYID(simpar), i, PINDX(p+i), dramp, vsig,jbp_csound, ibp_csound, VdotR, dv.x, dv.y);
                            dt = 1e-10;
                        }
                        ibp->dt = MIN(ibp->dt,dt);
                        if(dt < Dtime){
                            Dtime = dt;
                            // isave = id;
                        }
                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
                ibp->die = die;
				/*
                ibp->dte = dte;
                ibp->dke = dke;
				*/
                ibp->ax = fx/ibp->mass;
                ibp->ay = fy/ibp->mass;
                if(isnan(fx)){
                    DEBUGPRINT("P%d has nan %d : %d %d : %g %g %ld in xymin= %g %g\n",
                            MYID(simpar), i, ix,iy, ibp->x,ibp->y, PINDX(ibp),xmin, ymin);
                }

            }
            free(p);free(neighbors); free(neighwork);

        }
        free(vorocorner);
    }
    my_free(VORORK4_TBPP(simpar));

//  DEBUGPRINT("P%d is exiting here\n", MYID(simpar)); exit(9);

    postype TDtime;
    MPI_Allreduce(&Dtime, &TDtime, 1, MPI_POSTYPE, MPI_MIN,  MPI_COMM(simpar));
    Dtime = TDtime;

    int i;
    postype dmax=0;
//  postype eps2 = KH_EPS(simpar)*KH_EPS(simpar);
#ifdef _OPENMP
#pragma omp parallel for reduction(max: dmax)
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly))
		{
			bp[i].ax += GAS_ACCX(simpar);
			bp[i].ay += GAS_ACCY(simpar);
	        bp[i].vx += bp[i].ax *Dtime; 
			bp[i].vy += bp[i].ay *Dtime; 
			bp[i].x += bp[i].vx *Dtime; 
			bp[i].y += bp[i].vy *Dtime; 
			dmax = MAX(dmax, fabs(bp[i].ay)); 
			bp[i].x = fmod(bp[i].x+Lx,Lx); 
			bp[i].y = fmod(bp[i].y+Ly,Ly); 
			bp[i].w2old = bp[i].w2;
		}
		else {
			bp[i].vx = bp[i].vy = bp[i].ax = bp[i].ay = 0;
		}
    }
    // migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);

// This is for centroid shift.
	if(GAS_FCENTROID(simpar) > 0 ){
	    if(GAS_Kappa(simpar)>0) det2d_dpqRK4(simpar,paddingAllTreeParticles);
    // Update the linked list 
		mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingAllTreeParticles);

    // repositioning the memory space 
	    bp = VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for 
#endif
	    for(iy=1;iy<my-1;iy++){ 
			int mp=2000; 
			Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp); 
			postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a; 
			int ix; 
			for(ix=1;ix<mx-1;ix++){ 
				int np; 
				treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np); 
				int nneigh; 
				Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh); 
				Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh); 
				int i; 
				for(i=0;i<np;i++){ 
					Voro2D_point center; 
					center.x = p[i].x; 
					center.y = p[i].y; 
					center.indx = PINDX(p+i); 
					center.w2 = p[i].w2; 
					
					treevorork4particletype *ibp = p[i].bp; 
					int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
					// in this case ax, ay are used for the centroid vector
					Voro2D_Corner centroid = Centroid2DPolygon(vorocorner);
					ibp->ax = centroid.x;
					ibp->ay = centroid.y; 
				} 
				free(p);free(neighbors); free(neighwork); 
			} 
			free(vorocorner); 
		} 
		my_free(VORORK4_TBPP(simpar));
		float fshift = GAS_FCENTROID(simpar);
#ifdef _OPENMP
#pragma omp parallel for 
#endif
	    for(i=0;i<VORO_NP(simpar);i++){ 
//			if(bp[i].y >=0.1*Ly && bp[i].y < 0.9*Ly)
			if(targetBP(bp+i, Lx, Ly))
			{
				bp[i].x += fshift*bp[i].ax; // move it to the centroid  with a factor of shift
				bp[i].y += fshift*bp[i].ay; 
   		     	bp[i].x = fmod(bp[i].x+Lx,Lx);
		        bp[i].y = fmod(bp[i].y+Ly,Ly);
			}
		} 
		// migrate particles between mpi ranks 
		migrateTreeVorork4Particles(simpar);
	}
//
//
	if(GAS_Kappa(simpar)>0) det2d_dpqRK4(simpar,paddingAllTreeParticles);
    // Update the linked list
    mkLinkedList2D(simpar, cellsize, xmin,ymin,xmax,ymax,  paddingAllTreeParticles);


    // repositioning the memory space
    bp = VORORK4_TBP(simpar);



#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(iy=1;iy<my-1;iy++){
        int mp=2000;
        Voro2D_Corner *vorocorner = (Voro2D_Corner*)malloc(sizeof(Voro2D_Corner)*mp);
        postype dlx,dly,dl,dvx,dvy,dv,ax,ay,a;
        int ix;
        for(ix=1;ix<mx-1;ix++){
            int np;
            treevorork4particletype *p = find2DCellBP(simpar,ix,iy,&np);
            int nneigh;
            Voro2D_point *neighbors = find2DNeighborBP(simpar,ix,iy,&nneigh);
            Voro2D_point *neighwork = (Voro2D_point*)malloc(sizeof(Voro2D_point)*nneigh);
            int i;
            for(i=0;i<np;i++){
                Voro2D_point center;
                center.x = p[i].x;
                center.y = p[i].y;
                center.indx = PINDX(p+i);
                center.w2 = p[i].w2;

                treevorork4particletype *ibp = p[i].bp;
                int ip = Voro2D_FindVC(&center,neighbors, neighwork,nneigh, vorocorner,mp,boxsize);
//              ibp->w2 = ibp->w2ceil = center.w2ceil;
                // These are to use register 
                postype ibp_vx,ibp_vy,ibp_csound,ibp_pressure,ibp_den;
                ibp_vx = ibp->vx;
                ibp_vy = ibp->vy;
                ibp_csound = ibp->csound;
                ibp_pressure = ibp->pressure;
                ibp_den = ibp->den;

//                ibp->volume = Area2DPolygon(vorocorner, mp);
                get2dAreaAvgNeighorPressure(ibp,vorocorner, neighwork,bp);




                Voro2D_Corner *tmp,*tmp2;
                tmp = vorocorner;
                int j;
//                double die, dte,dke,fx,fy;
//               die = dte = dke = fx = fy = 0;
				double die, cx,cy;
				die = cx = cy = 0;
                do {
                    if(tmp->upperrelated >=0){
                        // These are to use register 
                        treevorork4particletype *jbp =  (treevorork4particletype*)(neighwork[tmp->upperrelated].bp);
                        postype jbp_vx = jbp->vx;
                        postype jbp_vy = jbp->vy;
                        postype jbp_csound = jbp->csound;
//                        postype jbp_pressure = jbp->pressure;
						postype jbp_pressure = getNeighborPressure(jbp,ibp);
                        postype jbp_den = jbp->den;

                        Voro2D_point line;
                        tmp2 = tmp->upperlink;
                        line.x = tmp2->x - tmp->x;
                        line.y = tmp2->y - tmp->y;
                        Voro2D_point dS = voro2D_norm(&line);
                        postype facearea = Vec2DLength(tmp,tmp2);
                        dS.x = facearea*dS.x;
                        dS.y = facearea*dS.y;
//                      postype pi = Half*(jbp_pressure + ibp_pressure);
                        postype pi = VoroRK4_Pressure2D(
                                ibp_pressure,jbp_pressure, tmp, neighwork, simpar,RT);

                        Voro2D_point uij,ua,ub;
                        uij.x = (jbp_vx - ibp_vx);
                        uij.y = (jbp_vy - ibp_vy);

                        Voro2D_point dr = EunhaVec2DSub(jbp,ibp);

                        postype dramp = sqrt(Vec2DDotP(&dr, &dr));
                        Voro2D_point er;
                        er.x = dr.x/dramp;
                        er.y = dr.y/dramp;


                        postype rvel = Vec2DDotP(&er, &uij);
                        if(rvel<0){ 
							postype wcomp = sqrt(ibp->w2)+sqrt(jbp->w2);
							postype scaleFactor = (wcomp > etavis ? wcomp : etavis);
							postype drampScale = dramp/scaleFactor; 
							postype mu = rvel /* Voronoi-AV-reform: no length regularization */; 
							postype meanden = 0.5*(ibp_den + jbp_den); 
							postype meanCsound = 0.5*(ibp_csound + jbp_csound); 
							pi = pi +(-alphavis * meanCsound*mu + betavis*mu*mu)*meanden;
                        }

                        // for the internal energy
                        Voro2D_point uradix_ui = get2dUpqradRk4(ibp,jbp,dtold);
						die += -pi * Vec2DDotP(&uradix_ui,&dS);

                    }
                    tmp = tmp->upperlink;
                } while( tmp != vorocorner);
                ibp->die = die;
//                ibp->ax = fx/ibp->mass;
//                ibp->ay = fy/ibp->mass;
            }
            free(p);free(neighbors); free(neighwork);
        }
        free(vorocorner);
    }
    my_free(VORORK4_TBPP(simpar));
    my_free(VORO_BASICCELL(simpar));

    // update the w2ceil
    postype dmean = SIMBOX(simpar).x.max/NX(simpar);
//  DEBUGPRINT("P%d is now updating the internal energy\n", MYID(simpar));
	// split getw2forHydroParticle and pressure update because the former uses the latter.
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
//		if(bp[i].y >=0.1*Ly && bp[i].y < 0.9*Ly)
		if(targetBP(bp+i, Lx, Ly))
		{
			if(GAS_Kappa(simpar) <0) { 
				bp[i].w2 = -GAS_Kappa(simpar); 
			} 
			else if (GAS_Kappa(simpar) >0){ 
          		bp[i].w2hydro = getw2forHydroParticle(simpar,(bp+i),Dtime);
				applyW2Controls(simpar, bp+i, Dtime);
			} 
		}
	}
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
//		if(bp[i].y >=0.1*Ly && bp[i].y < 0.9*Ly)
		if(targetBP(bp+i, Lx, Ly))
		{
	        bp[i].ie += bp[i].die * Dtime; 
			bp[i].den  = bp[i].mass/bp[i].volume; 
			bp[i].pressure = bp[i].ie / bp[i].volume * (Gamma-1); 
			bp[i].csound = sqrt(Gamma*bp[i].pressure/bp[i].den); 
			if(bp[i].volume ==0) 
				DEBUGPRINT("P%d has wrong volume at i= %d with den= %g at xy= %g %g\n", MYID(simpar), 
						i,bp[i].den, bp[i].x, bp[i].y); 
			if(isnan(bp[i].csound)){ 
				DEBUGPRINT("P%d has nan at the sound speed = %d with" 
						"id= %ld: pressure= %g den= %g Delta IE=%g dIE= %g Dt= %g\n", 
						MYID(simpar), i,PINDX(bp+i), bp[i].pressure, bp[i].den, bp[i].ie,bp[i].die,Dtime); 
				exit(9);
			}
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);
    return Dtime;
}

double exam2d_vph_rk4_int(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		){
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	postype xmin,ymin,xmax,ymax,OrderOfAccuracy;
	postype Courant = GAS_COURANT(simpar);
	postype Gamma = GAS_GAMMA(simpar);

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	postype halo_width = gfs_kepler_halo_width(cellsize);
	static int kepler_halo_banner = 0;
	if(!kepler_halo_banner && MYID(simpar) == 0){
		fprintf(stderr, "[KEPLER_HALO] cells=%.6g cellsize=%.9g width=%.9g\n",
			cellsize > 0 ? (double)(halo_width / cellsize) : 1.0,
			(double)cellsize, (double)halo_width);
		kepler_halo_banner = 1;
	}
	xmin = Xmin_HydroExam(simpar)-halo_width;
	ymin = Ymin_HydroExam(simpar)-halo_width;
	xmax = Xmax_HydroExam(simpar)+halo_width;
	ymax = Ymax_HydroExam(simpar)+halo_width;

	OrderOfAccuracy = VoroAccuracyOrder(simpar);
//	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has x/y minmax= %g %g : %g %g ::: %g\n", MYID(simpar), xmin,ymin,xmax,ymax, cellsize);

	int nx,ny;
	nx = NX(simpar);
	ny = NY(simpar);


    int i;
    postype Dtime,dt;
    postype Lx = SIMBOX(simpar).x.max;
    postype Ly = SIMBOX(simpar).y.max;

	for(i=0;i<VORO_NP(simpar);i++) {
		bp[i].w2old = bp[i].w2;
		bp[i].rk4.w2backup = bp[i].w2;
	}
	// Runge-Kutta 4-th order time evolution of r and vr
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, 1);
//	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has passed updateDenW2P...()\n", MYID(simpar));
    Dtime = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);

	bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){ 
		bp[i].rk4.k1x = bp[i].vx*Dtime;
        bp[i].rk4.k1y = bp[i].vy*Dtime;
        bp[i].rk4.k1vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k1vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k1ie = bp[i].die*Dtime;
    }
    // RK4 second
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += bp[i].rk4.k1x*0.5;
        bp[i].y += bp[i].rk4.k1y*0.5;
        bp[i].vx += bp[i].rk4.k1vx*0.5;
        bp[i].vy += bp[i].rk4.k1vy*0.5;
        bp[i].ie += bp[i].rk4.k1ie*0.5;
        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
	migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has passed updateDenW2P...()\n", MYID(simpar));
    dt = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
        paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k2x = bp[i].vx*Dtime;
        bp[i].rk4.k2y = bp[i].vy*Dtime;
        bp[i].rk4.k2vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k2vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k2ie = bp[i].die*Dtime;
    }
    // RK4 third
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += (bp[i].rk4.k2x-bp[i].rk4.k1x)*0.5;
        bp[i].y += (bp[i].rk4.k2y-bp[i].rk4.k1y)*0.5;
        bp[i].vx += (bp[i].rk4.k2vx-bp[i].rk4.k1vx)*0.5;
        bp[i].vy += (bp[i].rk4.k2vy-bp[i].rk4.k1vy)*0.5;
        bp[i].ie += (bp[i].rk4.k2ie-bp[i].rk4.k1ie)*0.5;

        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
    // migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has passed updateDenW2P...()\n", MYID(simpar));
	dt = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
		paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k3x = bp[i].vx*Dtime;
        bp[i].rk4.k3y = bp[i].vy*Dtime;
        bp[i].rk4.k3vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k3vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k3ie = bp[i].die*Dtime;
    }
    // RK4 fourth
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += bp[i].rk4.k3x - bp[i].rk4.k2x*0.5; 
		bp[i].y += bp[i].rk4.k3y - bp[i].rk4.k2y*0.5; 
		bp[i].vx += bp[i].rk4.k3vx - bp[i].rk4.k2vx*0.5; 
		bp[i].vy += bp[i].rk4.k3vy - bp[i].rk4.k2vy*0.5; 
		bp[i].ie += bp[i].rk4.k3ie - bp[i].rk4.k2ie*0.5;

        bp[i].x = fmod(bp[i].x+Lx, Lx); 
		bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
    // migrate particles between mpi ranks
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has passed updateDenW2P...()\n", MYID(simpar));
    dt = getAccVoro2D(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
		paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k4x = bp[i].vx*Dtime;
        bp[i].rk4.k4y = bp[i].vy*Dtime;
        bp[i].rk4.k4vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k4vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k4ie = bp[i].die*Dtime;
    }
    // migrate particles between mpi ranks
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x -= bp[i].rk4.k3x;
        bp[i].y -= bp[i].rk4.k3y;
        bp[i].vx -= bp[i].rk4.k3vx;
        bp[i].vy -= bp[i].rk4.k3vy;
        bp[i].ie -= bp[i].rk4.k3ie;
        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
	// migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

    // to finalize ke & ie updates 
	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
    // Update position and velocity using RK4
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
//		if(bp[i].y >=0.1*Ly && bp[i].y < 0.9*Ly)
		if(targetBP(bp+i, Lx, Ly))
		{
			bp[i].x  += (bp[i].rk4.k1x +2*bp[i].rk4.k2x +2*bp[i].rk4.k3x +bp[i].rk4.k4x )/6.; 
			bp[i].y  += (bp[i].rk4.k1y +2*bp[i].rk4.k2y +2*bp[i].rk4.k3y +bp[i].rk4.k4y )/6.; 
			bp[i].vx += (bp[i].rk4.k1vx+2*bp[i].rk4.k2vx+2*bp[i].rk4.k3vx+bp[i].rk4.k4vx)/6.; 
			bp[i].vy += (bp[i].rk4.k1vy+2*bp[i].rk4.k2vy+2*bp[i].rk4.k3vy+bp[i].rk4.k4vy)/6.; 
			bp[i].ie += (bp[i].rk4.k1ie+2*bp[i].rk4.k2ie+2*bp[i].rk4.k3ie+bp[i].rk4.k4ie)/6.;

	        bp[i].x = fmod(bp[i].x+Lx,Lx); 
			bp[i].y = fmod(bp[i].y+Ly,Ly);
		}
    }

    // migrate particles between mpi ranks 
    migrateTreeVorork4Particles(simpar);

	//centroid shift
	if(GAS_FCENTROID(simpar)>0) 
		exam2d_centroidShift(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);

	// update volume & density with one-step evolved positions 
    exam2dUpdateVol(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);
	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has passed exam2dUpdateVol...()\n", MYID(simpar));

	bp = VORORK4_TBP(simpar);
	postype dmean = SIMBOX(simpar).x.max/NX(simpar);
	// split getw2forHydroParticle and pressure update because the former uses the latter.
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly))
		{
			if(GAS_Kappa(simpar) <0) { 
				bp[i].w2 = -GAS_Kappa(simpar); 
			} 
			else if (GAS_Kappa(simpar) >0){ 
          		bp[i].w2hydro = getw2forHydroParticle(simpar,(bp+i),Dtime);
				applyW2Controls(simpar, bp+i, Dtime);
			} 
		}
	}
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly))
		{
			bp[i].den = bp[i].mass/bp[i].volume; 
			bp[i].pressure = bp[i].ie/bp[i].volume * (Gamma-1); 
			bp[i].csound = sqrt(Gamma*bp[i].pressure/bp[i].den); 
			if(bp[i].volume ==0) 
				DEBUGPRINT("P%d has wrong volume at i= %d with den= %g at xy= %g %g\n", MYID(simpar), 
						i,bp[i].den, bp[i].x, bp[i].y); 
			if(isnan(bp[i].csound)){ 
				DEBUGPRINT("P%d has nan at the sound speed = %d with" 
						"id= %zu: pressure= %g den= %g Delta IE=%g dIE= %g Dt= %g\n", 
						MYID(simpar), i,PINDX(bp+i), bp[i].pressure, bp[i].den, bp[i].ie,bp[i].die,Dtime); 
				exit(9);
			}
		}
		else {
			bp[i].vx = bp[i].vy = 0;
			bp[i].w2= bp[i].rk4.w2backup;
		}
    }
    return Dtime;
}

/* ================================================================
 *  periodic_postStage_kNN / periodic_postStage_blend:
 *  Default postStage callbacks for periodic boundary models (KH etc.).
 *  Wrap x,y and migrate particles between MPI ranks.
 * ================================================================ */
/* Preserve in-domain coordinates bitwise; adding/subtracting a box can
 * invalidate a certified Laguerre bound through coordinate roundoff. */
void periodic_postStage_kNN(SimParameters *simpar){
	postype Lx = SIMBOX(simpar).x.max - SIMBOX(simpar).x.min;
	postype Ly = SIMBOX(simpar).y.max - SIMBOX(simpar).y.min;
	size_t p_size = TVORORK4_DDINFO(simpar)[0].n_size;
	char *raw = (char*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;
	for(i=0;i<np;i++){
		treevorork4particletype *bp = (treevorork4particletype*)(raw + i*p_size);
		if(bp->x < 0 || bp->x >= Lx) bp->x = fmod(bp->x + Lx, Lx);
		if(bp->y < 0 || bp->y >= Ly) bp->y = fmod(bp->y + Ly, Ly);
	}
	migrateTreeVorork4Particles(simpar);
}

void periodic_postStage_blend(SimParameters *simpar){
	postype Lx = SIMBOX(simpar).x.max - SIMBOX(simpar).x.min;
	postype Ly = SIMBOX(simpar).y.max - SIMBOX(simpar).y.min;
	treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;
	for(i=0;i<np;i++){
		if(sbp[i].x < 0 || sbp[i].x >= Lx) sbp[i].x = fmod(sbp[i].x + Lx, Lx);
		if(sbp[i].y < 0 || sbp[i].y >= Ly) sbp[i].y = fmod(sbp[i].y + Ly, Ly);
	}
	migrateTreeVorork4Particles(simpar);
}

/* Bounded Kepler research branch: sites evolve freely inside the static
 * 1024-gon. An attempted wall crossing fails visibly until a tested
 * specular impact and wall impulse/torque ledger are installed. */
static int gfs_wall_runtime_active=0,gfs_wall_stage_failed=0;
static int gfs_circle_events_mode(void){
    const char *value=getenv("GFS_KEPLER_CIRCLE_EVENTS");
    return value && strcmp(value,"1")==0;
}
void fixed_polygon_postStage_blend(SimParameters *simpar){
	const double apothem=2.75*cos(M_PI/(double)GFS_FIXEDPOLY_SIDES);
	const double step=2.0*M_PI/(double)GFS_FIXEDPOLY_SIDES;
	treevorostressrk4particletype *sbp=(treevorostressrk4particletype*)VORORK4_TBP(simpar);
	const int np=VORO_NP(simpar);
	if(gfs_circle_events_mode()){
		for(int i=0;i<np;i++){
			const double r=hypot(sbp[i].x-3.,sbp[i].y-3.),penetration=r-2.75;
			if(!isfinite(r) || penetration>=0.){
				if(gfs_wall_runtime_active){
					if(!isfinite(r)||penetration>1.e-6){gfs_wall_stage_failed=1;return;}
					continue; /* predictor only; observer checks accepted domain */
				}
				fprintf(stderr,"[CIRCLE_CROSSING_WITHOUT_TRANSACTION] id=%zu r=%.17g\n",(size_t)PINDX(sbp+i),r);
				MPI_Abort(MPI_COMM(simpar),98);
			}
		}
		migrateTreeVorork4Particles(simpar);return;
	}
	for(int i=0;i<np;i++){
		const double cx=sbp[i].x-3.0,cy=sbp[i].y-3.0;
		if(hypot(cx,cy)<apothem) continue;
		for(int k=0;k<GFS_FIXEDPOLY_SIDES;k++){
			const double angle=((double)k+0.5)*step;
			const double penetration=cx*cos(angle)+cy*sin(angle)-apothem;
			if(penetration>=0 && gfs_wall_runtime_active){
                if(!isfinite(penetration) || penetration>1.e-6){gfs_wall_stage_failed=1;return;}
                continue; /* trial predictor only; final domain checked before commit */
            }
            const double touch_tol=32.*DBL_EPSILON*
                fmax(2.75,fabs(cx)+fabs(cy));
            if(penetration>=0 && penetration<=touch_tol) continue;
			if(penetration>touch_tol){
				fprintf(stderr,"[FIXED_POLYGON_CROSSING] id=%zu xy=(%.17g,%.17g) side=%d penetration=%.17g\n",
					(size_t)PINDX(sbp+i),(double)sbp[i].x,(double)sbp[i].y,k,penetration);
				MPI_Abort(MPI_COMM(simpar),98);
			}
		}
	}
	migrateTreeVorork4Particles(simpar);
}

/* walls_xy_postStage_blend: reflecting walls on all four sides.
 * Used by the 2D Sedov blast wave. Mirror logic identical to wallx but
 * applied to both x and y; both axes also clamp near-wall particles
 * to half-IC-spacing inside the box to prevent density pile-up.
 *
 * Sedov2D-specific: a particle with indx == nx*ny is the central anchor
 * (sentinel value, never produced by regular IC layouts). It is pinned
 * to the box center with zero velocity to keep the blast geometric center
 * fixed during the rebound. */
void walls_xy_postStage_blend(SimParameters *simpar){
	postype xlo = SIMBOX(simpar).x.min, xhi = SIMBOX(simpar).x.max;
	postype ylo = SIMBOX(simpar).y.min, yhi = SIMBOX(simpar).y.max;
	postype dx_min = 0.5 * (xhi - xlo) / (postype)NX(simpar);
	postype dy_min = 0.5 * (yhi - ylo) / (postype)NY(simpar);
	postype cx = 0.5 * (xlo + xhi);
	postype cy = 0.5 * (ylo + yhi);
	size_t anchor_idx = (size_t)NX(simpar) * (size_t)NY(simpar);
	treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;
	for(i=0;i<np;i++){
		if(PINDX(sbp+i) == anchor_idx){
			/* Phase 1 rebuilds ie from E−kinetic. Zeroing the pin velocity
			 * would drop that kinetic energy out of the budget. */
			if(sedov_phase1_on()){
				postype m = sbp[i].mass;
				sbp[i].ie += (postype)0.5 * m * (sbp[i].vx*sbp[i].vx + sbp[i].vy*sbp[i].vy);
			}
			sbp[i].x = cx; sbp[i].y = cy;
			sbp[i].vx = 0; sbp[i].vy = 0;
			sbp[i].ax = 0; sbp[i].ay = 0;
			continue;
		}
		if(sbp[i].x < xlo){ sbp[i].x = 2.0*xlo - sbp[i].x; sbp[i].vx = -sbp[i].vx; }
		if(sbp[i].x > xhi){ sbp[i].x = 2.0*xhi - sbp[i].x; sbp[i].vx = -sbp[i].vx; }
		if(sbp[i].y < ylo){ sbp[i].y = 2.0*ylo - sbp[i].y; sbp[i].vy = -sbp[i].vy; }
		if(sbp[i].y > yhi){ sbp[i].y = 2.0*yhi - sbp[i].y; sbp[i].vy = -sbp[i].vy; }
		if(sbp[i].x < xlo + dx_min){ sbp[i].x = xlo + dx_min; if(sbp[i].vx < 0) sbp[i].vx = 0; }
		if(sbp[i].x > xhi - dx_min){ sbp[i].x = xhi - dx_min; if(sbp[i].vx > 0) sbp[i].vx = 0; }
		if(sbp[i].y < ylo + dy_min){ sbp[i].y = ylo + dy_min; if(sbp[i].vy < 0) sbp[i].vy = 0; }
		if(sbp[i].y > yhi - dy_min){ sbp[i].y = yhi - dy_min; if(sbp[i].vy > 0) sbp[i].vy = 0; }
	}
	migrateTreeVorork4Particles(simpar);
}

/* wallx_postStage_blend: reflecting walls in x, periodic in y.
 * Reflect any overshoot, then clamp near-wall particles so they keep at least
 * dx_min away from each wall — otherwise the wall mirror sits ~2·x away and
 * halves the Voronoi cell width, producing a density pile-up at the wall.
 * dx_min is taken to be 0.5 * (Lx / NX), i.e. half the IC grid spacing. */
void wallx_postStage_blend(SimParameters *simpar){
	postype xlo = SIMBOX(simpar).x.min, xhi = SIMBOX(simpar).x.max;
	postype Ly  = SIMBOX(simpar).y.max - SIMBOX(simpar).y.min;
	postype dx_ic = (xhi - xlo) / (postype)NX(simpar);
	postype dx_min = 0.5 * dx_ic;
	treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int np = VORO_NP(simpar);
	int i;
	for(i=0;i<np;i++){
		if(sbp[i].x < xlo){ sbp[i].x = 2.0*xlo - sbp[i].x; sbp[i].vx = -sbp[i].vx; }
		if(sbp[i].x > xhi){ sbp[i].x = 2.0*xhi - sbp[i].x; sbp[i].vx = -sbp[i].vx; }
		if(sbp[i].x < xlo + dx_min){ sbp[i].x = xlo + dx_min; if(sbp[i].vx < 0) sbp[i].vx = 0; }
		if(sbp[i].x > xhi - dx_min){ sbp[i].x = xhi - dx_min; if(sbp[i].vx > 0) sbp[i].vx = 0; }
		sbp[i].y = fmod(sbp[i].y + Ly, Ly);
	}
	migrateTreeVorork4Particles(simpar);
}

/* dK rate-limiter (entropy_mode=1 only): clamp |dK|*dt_ref/K <= rate_max.
 * Uses first-step Dtime as dt_ref so clamp does NOT loosen when dt collapses
 * during a runaway. Bounds K growth absolutely (per fixed reference time).
 * Off when GAS_DKRATEMAX==0. */
static void clamp_dK_rate_limiter(SimParameters *simpar, postype Dtime)
{
	static postype dt_ref = 0;
	static int entry_diag_done = 0;
	postype rate_max = (postype)GAS_DKRATEMAX(simpar);
	if(!entry_diag_done){
		if(MYID(simpar) == 0){
			fprintf(stderr, "[DK_LIMIT_ENTRY] rate_max=%.6f em=%d Dtime=%.3e K_floor=%.3e\n",
				(double)rate_max, GAS_ENTROPY_MODE(simpar),
				(double)Dtime, (double)GAS_K_FLOOR(simpar));
			fflush(stderr);
		}
		entry_diag_done = 1;
	}
	if(rate_max <= 0 || GAS_ENTROPY_MODE(simpar) != 1) return;
	if(dt_ref <= 0){
		if(Dtime > 0){
			dt_ref = Dtime;
			if(MYID(simpar) == 0){
				fprintf(stderr, "[DK_LIMIT] dt_ref initialized = %.3e (rate_max=%.3f)\n",
					(double)dt_ref, (double)rate_max);
				fflush(stderr);
			}
		} else {
			return;
		}
	}
	postype K_floor_rl = (postype)GAS_K_FLOOR(simpar);
	treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	int n = VORO_NP(simpar);
	int i;
	int nclamp = 0;
	postype absdK_pre = 0, absdK_post = 0;
	for(i=0;i<n;i++){
		postype Ki = (postype)sbp[i].stress.K;
		postype Ksafe = (Ki > K_floor_rl) ? Ki : K_floor_rl;
		postype dKmax = rate_max * Ksafe / dt_ref;
		postype dKi = (postype)sbp[i].stress.dK;
		postype adKi = (dKi >= 0) ? dKi : -dKi;
		if(adKi > absdK_pre) absdK_pre = adKi;
		if(dKi >  dKmax){ sbp[i].stress.dK = (float)( dKmax); nclamp++; }
		else if(dKi < -dKmax){ sbp[i].stress.dK = (float)(-dKmax); nclamp++; }
		postype dKf = (postype)sbp[i].stress.dK;
		postype adKf = (dKf >= 0) ? dKf : -dKf;
		if(adKf > absdK_post) absdK_post = adKf;
	}
	{
		static int rate_diag_count = 0;
		if(rate_diag_count < 20 && MYID(simpar) == 0){
			fprintf(stderr, "[DK_LIMIT_TICK] nclamp=%d/%d absdK pre=%.3e post=%.3e dt_ref=%.3e\n",
				nclamp, n, (double)absdK_pre, (double)absdK_post, (double)dt_ref);
			fflush(stderr);
			rate_diag_count++;
		}
	}
	(void)nclamp;
}

/* ================================================================
 *  exam2d_vph_rk4_int_blend:
 *  RK4 integrator with NS stress + HLLC + CD10 two-tier blending.
 *  Uses treevorostressrk4particletype for stress fields.
 *  Same RK4 structure as exam2d_vph_rk4_int, but calls
 *  updateDenW2Pressure2DBlend and getAccVoro2DBlend.
 * ================================================================ */
/* GFS_W2_LINEAR helpers (see gfs_w2lin_on). */
static long gfs_w2lin_nclip = 0;
static void gfs_w2lin_start(SimParameters *simpar, treevorostressrk4particletype *sbp, int np,
		int (*targetBP)(treevorork4particletype*, postype, postype), postype Lx, postype Ly){
	postype dto = GAS_dtold(simpar);
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<np;i++){
		treevorork4particletype *b = (treevorork4particletype*)(sbp+i);
		postype Wn = b->w2;
		postype rate = 0;
		if(targetBP(b, Lx, Ly) && dto > 0){
			b->w2hydro = getw2forHydroParticle(simpar, b, dto);
			applyW2Controls(simpar, b, dto);   /* sets b->w2 = target (<= w2ceil) */
			postype Wt = b->w2;
			/* Margin: target <= w2ceil/2, so the ceiling clip in det2d_dpqRK4
			 * (a weight change that P dV does not see) needs the nearest
			 * distance to shrink by ~30% within one step. */
			if(Wt > 0.5*b->w2ceil) Wt = 0.5*b->w2ceil;
			rate = (Wt - Wn)/dto;
			postype wm = sqrt((double)(Wn > Wt ? Wn : Wt));
			postype rmax = 2*b->csound*wm;
			if(rate >  rmax) rate =  rmax;
			if(rate < -rmax) rate = -rmax;
		}
		b->w2 = Wn;
		b->w2old = Wn;
		b->w2hydro = rate;
	}
}
/* W = W_n + cdt*Wdot (W_n in rk4.w2backup), w2old = w2. */
static void gfs_w2lin_set(treevorostressrk4particletype *sbp, int np, postype cdt){
	int i; long nc = 0;
	for(i=0;i<np;i++){
		postype W = sbp[i].rk4.w2backup + cdt*sbp[i].w2hydro;
		if(W < 0){ W = 0; nc++; }
		if(W > sbp[i].w2ceil) nc++;   /* det2d_dpqRK4 will clip it */
		sbp[i].w2 = W;
		sbp[i].w2old = W;
	}
	gfs_w2lin_nclip += nc;
}
/* GFS_VOL_AUDIT: add w*dt*(booked dV/dt) of this stage. */
static void vaud_stage(treevorostressrk4particletype *sbp, int np, postype wdt){
	int i;
	for(i=0;i<np;i++){
		size_t id = (size_t)PINDX((treevorork4particletype*)(sbp+i));
		if(id < vaud_cap) vaud_book[id] += (double)wdt*vaud_rate[id];
	}
}
/* GFS_VOL_AUDIT: close the previous step against the current tessellation. */
static void vaud_close(SimParameters *simpar, treevorostressrk4particletype *sbp, int np,
		int (*targetBP)(treevorork4particletype*, postype, postype), postype Lx, postype Ly){
	static int st = 0; static double pw_cum = 0, pws_cum = 0;
	double ra = 0, vs = 0, pw = 0, pws = 0, wb = 0; int i, nres = 0;
	size_t max_id = 0;
	for(i=0;i<np;i++){ size_t id = (size_t)PINDX((treevorork4particletype*)(sbp+i)); if(id > max_id) max_id = id; }
	vaud_ensure(max_id);
	for(i=0;i<np;i++){
		size_t id = (size_t)PINDX((treevorork4particletype*)(sbp+i));
		double V = (double)sbp[i].volume;
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly) && vaud_have[id]){
			double r = V - vaud_vprev[id] - vaud_book[id];
			ra += fabs(r); vs += V; nres++;
			pw += (double)sbp[i].pressure*fabs(r);
			pws += (double)sbp[i].pressure*r;
			wb += fabs(vaud_book[id]);
		}
		vaud_vprev[id] = V; vaud_book[id] = 0; vaud_have[id] = 1;
	}
	if(nres > 0 && MYID(simpar) == 0){
		st++; pw_cum += pw; pws_cum += pws;
		fprintf(stderr, "[VAUD] step=%d n=%d res_abs/V=%.3e booked_abs/V=%.3e unbooked_PdV_abs=%.3e signed=%.3e cum_abs=%.3e cum_signed=%.3e w2clip=%ld\n",
			st, nres, ra/vs, wb/vs, pw, pws, pw_cum, pws_cum, gfs_w2lin_nclip);
	}
}

/* Read-only RK stage diagnostics and an optional externally supplied step
 * ceiling. Defaults do not alter the operator or add MPI collectives. */
static int gfs_rk4_context_step = 0;
static double gfs_rk4_context_time = 0, gfs_rk4_step_ceiling = 0;
/* Separate from the immutable step-start context: physical exterior states
 * and time-dependent sources need the actual state evaluation time. */
static double gfs_material_evaluation_time = NAN;
static int gfs_material_evaluation_phase = 0;
int gfs_material_native_evaluation_time(double *time,int *phase){
 if(!gfs_material_evaluation_phase)return 0;
 if(time)*time=gfs_material_evaluation_time;
 if(phase)*phase=gfs_material_evaluation_phase;
 return 1;
}
static void gfs_material_evaluation_clear(void){
 gfs_material_evaluation_phase=0;gfs_material_evaluation_time=NAN;
}
static int gfs_material_evaluation_set(double start,double h,int phase){
 double time;gfs_material_evaluation_clear();
 if(phase<1||phase>3||!gfs_material_ssprk2_rhs_time(start,h,phase==1?1:2,&time))return 0;
 gfs_material_evaluation_time=time;gfs_material_evaluation_phase=phase;
 if(getenv("GFS_MATERIAL_STAGE_TIME_AUDIT"))
  fprintf(stderr,"[MATERIAL_STAGE_TIME] start=%.17g trial_dt=%.17g phase=%d time=%.17g\n",start,h,phase,time);
 return 1;
}
static treevorostressrk4particletype *gfs_rk4_saved_start = NULL;
static int gfs_rk4_saved_count = 0;
static float gfs_rk4_saved_dtold = 0;
static SimParameters *gfs_rk4_saved_simpar = NULL;
void gfs_rk4_set_step_context(int step, double time, double ceiling){
	gfs_material_evaluation_clear();
	gfs_rk4_context_step = step;
	gfs_rk4_context_time = time;
	gfs_rk4_step_ceiling = ceiling;
}
/* Set only on entry to the actual native RK4 diagnostic-only path. */
static int gfs_circle_rhs_attested=0;
int gfs_circle_rhs_probe_attested(void){return gfs_circle_rhs_attested;}
static int gfs_circle_events_attested=0;
int gfs_circle_events_native_attested(void){return gfs_circle_events_attested;}
void gfs_rk4_get_dt_limit_context(int *step, double *time, int *stage){
	if(step) *step = gfs_rk4_context_step;
	if(time) *time = gfs_rk4_context_time;
	if(stage) *stage = dyn_stage_cur;
}
static void gfs_rk4_failure_snapshot(SimParameters *simpar,
		const treevorostressrk4particletype *data, int np,
		const char *label, postype dt, float dtold){
	char path[160];
	snprintf(path,sizeof(path),"khdiag.step%06d.%s.dat",gfs_rk4_context_step,label);
	FILE *f=fopen(path,"w+bx");
	if(!f){ fprintf(stderr,"[RK4_FAILURE_SNAPSHOT] cannot create %s\n",path); MPI_Abort(MPI_COMM(simpar),93); }
	int header[4]={-1,np,(int)sizeof(*data),1};
	int nx=NX(simpar),ny=NY(simpar);
	postype t=(postype)gfs_rk4_context_time;
    unsigned char weight_footer[52];size_t weight_off=0;
#define WG_FOOTER(value) do{memcpy(weight_footer+weight_off,&(value),sizeof(value));weight_off+=sizeof(value);}while(0)
    WG_FOOTER(t);WG_FOOTER(dt);WG_FOOTER(dtold);WG_FOOTER(nx);WG_FOOTER(ny);
    WG_FOOTER(SIMBOX(simpar).x.max);WG_FOOTER(SIMBOX(simpar).y.max);
    WG_FOOTER(GAS_AlphaVis(simpar));WG_FOOTER(GAS_BetaVis(simpar));
#undef WG_FOOTER
    uint64_t features=GFS_WEIGHT_FEATURE_INERTIA|GFS_WEIGHT_FEATURE_THERMAL64|(gfs_weight_native_active()?0:GFS_WEIGHT_FEATURE_FROZEN);
    char weight_error[256];
    if(weight_off!=52 || gfs_weight_snapshot_write(f,data,np,features,weight_footer,weight_error)){
        fprintf(stderr,"[WEIGHT_SNAPSHOT] %s\n",weight_error);MPI_Abort(MPI_COMM(simpar),99);
    }
    if(fclose(f))MPI_Abort(MPI_COMM(simpar),99);
    if(gfs_material_cylinder_mode()&&!strcmp(label,"material_ssp_stop")){
        /* SSP exhausted retries only after restoring the entire accepted
         * input. RunCylinder changes stream ownership after success, so
         * these companions belong to the same restored accepted instant.
         * Other RK4/stage diagnostics must never acquire this certificate. */
        if(np!=VORO_NP(simpar)||memcmp(data,VORORK4_TBP(simpar),(size_t)np*sizeof(*data)))
            MPI_Abort(MPI_COMM(simpar),99);
        gfs_material_cylinder_checkpoint_boundary(simpar,path,(double)t);
        fprintf(stderr,"[CYLINDER_FAILURE_CHECKPOINT] %s accepted restored input with stream/exterior companions t=%.17g; rejected trial not saved\n",path,(double)t);
    }
    fprintf(stderr,"[RK4_FAILURE_SNAPSHOT] %s np=%d t_start=%.17g; diagnostic state, not accepted restart\n",path,np,gfs_rk4_context_time);
    return;

	fwrite(&t,sizeof(postype),1,f); fwrite(&dt,sizeof(postype),1,f);
	fwrite(&dtold,sizeof(float),1,f); fwrite(&nx,sizeof(int),1,f); fwrite(&ny,sizeof(int),1,f);
	fwrite(&(SIMBOX(simpar).x.max),sizeof(postype),1,f); fwrite(&(SIMBOX(simpar).y.max),sizeof(postype),1,f);
	fwrite(&GAS_AlphaVis(simpar),sizeof(float),1,f); fwrite(&GAS_BetaVis(simpar),sizeof(float),1,f);
	if(ferror(f) || fclose(f)){ fprintf(stderr,"[RK4_FAILURE_SNAPSHOT] write failed %s\n",path); MPI_Abort(MPI_COMM(simpar),94); }
	fprintf(stderr,"[RK4_FAILURE_SNAPSHOT] %s np=%d t_start=%.17g; failed stage is not a restart state\n",path,np,gfs_rk4_context_time);
}
/* Called on the host before a GPU geometry abort. Serialize only the
 * accepted k1 input already retained by the strict one-rank diagnostic. */
void gfs_rk4_geometry_abort_snapshot(void){
	if(!gfs_rk4_saved_simpar || !gfs_rk4_saved_start || gfs_rk4_saved_count<=0) return;
	gfs_rk4_failure_snapshot(gfs_rk4_saved_simpar,gfs_rk4_saved_start,
		gfs_rk4_saved_count,"start_geometry",(postype)gfs_rk4_saved_dtold,gfs_rk4_saved_dtold);
	fprintf(stderr,"[RK4_GEOMETRY_ABORT_CHECKPOINT] accepted step-start saved; failed geometry is not serialized\n");
	fflush(stderr);
}
static void gfs_rk4_stage_diagnostic(SimParameters *simpar, const char *stage,
		postype h, int rhs_valid){
	static int configured = 0, strict = 0, audit_min = -1, audit_max = -1, save_failure = 0;
	static const char *audit_stage = NULL;
	static int geom_audit=0;
	static size_t audit_ids[64]; static int n_audit_ids = 0;
	static FILE *out = NULL;
	if(!configured){
		const char *s = getenv("GFS_FAIL_NONPOSITIVE_U");
		strict = s && atoi(s) > 0;
		s = getenv("GFS_RK4_FAILURE_SNAPSHOT"); save_failure=s && atoi(s)>0;
		if(save_failure && (!strict || NID(simpar)!=1)){
			fprintf(stderr,"[RK4_FAILURE_SNAPSHOT] requires strict diagnostic and exactly one MPI rank\n");
			MPI_Abort(MPI_COMM(simpar),95);
		}
		s = getenv("GFS_RK4_AUDIT_STEP_MIN"); if(s) audit_min = atoi(s);
		s = getenv("GFS_RK4_AUDIT_STEP_MAX"); if(s) audit_max = atoi(s);
		audit_stage = getenv("GFS_RK4_AUDIT_STAGE");
		const char *cursor=getenv("GFS_RK4_AUDIT_IDS");
		while(cursor && *cursor){
			while(*cursor==',' || *cursor==' ' || *cursor=='\t') cursor++;
			if(!*cursor) break;
			if(*cursor<'0' || *cursor>'9' || n_audit_ids>=64){
				fprintf(stderr,"[RK4_STAGE_AUDIT] invalid/over-capacity ID selection\n");
				MPI_Abort(MPI_COMM(simpar),98);
			}
			char *end=NULL;
			audit_ids[n_audit_ids++]=(size_t)strtoull(cursor,&end,10);
			cursor=end;
			if(*cursor && *cursor!=',' && *cursor!=' ' && *cursor!='\t'){
				fprintf(stderr,"[RK4_STAGE_AUDIT] malformed ID selection\n");
				MPI_Abort(MPI_COMM(simpar),98);
			}
		}
		const char *geom_env=getenv("GFS_VARPRESS_GEOM_AUDIT");
		geom_audit=geom_env && atoi(geom_env)>0;
		configured = 1;
	}
	int audit = audit_min >= 0 && gfs_rk4_context_step >= audit_min
		&& (audit_max < 0 || gfs_rk4_context_step <= audit_max)
		&& (!audit_stage || !audit_stage[0] || strcmp(audit_stage,stage)==0);
	if(!strict && !audit && !geom_audit) return;
	if(audit && !out){
		char path[128]; snprintf(path,sizeof(path),"rk4_stage_r%d.tsv",MYID(simpar));
		out = fopen(path,"w");
		if(!out){ fprintf(stderr,"[RK4_STAGE_AUDIT] cannot open %s\n",path); MPI_Abort(MPI_COMM(simpar),91); }
		fprintf(out,"step\tt_start\tstage\th\trhs_valid\tid\tx\ty\tmass\tV\trho_stored\tP_stored\tU_raw\tvx\tvy\tax_hydro\tay_hydro\tdie_stored\tUdot\tEhyd\tlinear_U_positive_dt\tconserved_FE_positive_dt\n");
	}
	treevorostressrk4particletype *p = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	const int thermal64 = gfs_thermal64_requested();
	if(save_failure && strcmp(stage,"k1_input")==0){
		int np=VORO_NP(simpar);
		if(np != gfs_rk4_saved_count){
			free(gfs_rk4_saved_start);
			gfs_rk4_saved_start=(treevorostressrk4particletype*)malloc((size_t)np*sizeof(*p));
			if(!gfs_rk4_saved_start) MPI_Abort(MPI_COMM(simpar),96);
			gfs_rk4_saved_count=np;
		}
		memcpy(gfs_rk4_saved_start,p,(size_t)np*sizeof(*p));
		gfs_rk4_saved_dtold=GAS_dtold(simpar);
		gfs_rk4_saved_simpar=simpar;
		/* Explicit diagnostic-only exit exercises the native abort/restart
		 * serialization without altering the accepted physical state. */
		const char *snapshot_test=getenv("GFS_RK4_SNAPSHOT_TEST_EXIT");
		if(snapshot_test && atoi(snapshot_test)>0){
			gfs_rk4_geometry_abort_snapshot(); exit(97);
		}
	}
	int bad = 0;
	double stage_U_min=INFINITY,stage_V_min=INFINITY;
	for(int i=0;i<VORO_NP(simpar);i++){
		const int tagged = thermal64 && GFS_T64_TAGGED(p[i]);
		double U=tagged ? GFS_T64_U(p[i]) : (double)p[i].ie;
		double V=tagged ? GFS_T64_V(p[i]) : (double)p[i].volume;
		double m=p[i].mass,vx=p[i].vx,vy=p[i].vy;
		if(geom_audit){stage_U_min=fmin(stage_U_min,U); stage_V_min=fmin(stage_V_min,V);}
		int invalid = !(U > 0) || !(V > 0) || !(m > 0)
			|| !isfinite(U) || !isfinite(V) || !isfinite(m) || !isfinite(vx) || !isfinite(vy);
		if(rhs_valid && (!isfinite(p[i].ax) || !isfinite(p[i].ay) || !isfinite(p[i].die) ||
			(thermal64 && !isfinite(GFS_T64_RHS(p[i]))))) invalid=1;
		if(invalid && bad++ < 8)
			fprintf(stderr,"[RK4_INVALID_STATE] r%d step=%d t=%.17g stage=%s id=%zu U=%.17g V=%.17g m=%.17g\n",MYID(simpar),gfs_rk4_context_step,gfs_rk4_context_time,stage,(size_t)PINDX((treevorork4particletype*)(p+i)),U,V,m);
		int emit=audit;
		if(emit && n_audit_ids>0){
			emit=0;
			size_t id=(size_t)PINDX((treevorork4particletype*)(p+i));
			for(int k=0;k<n_audit_ids;k++) if(audit_ids[k]==id){emit=1;break;}
		}
		if(emit){
			double A=NAN,linear=NAN,compatible=NAN;
			if(rhs_valid){
				A=thermal64 ? GFS_T64_RHS(p[i]) :
					(sedov_phase1_on() ? p[i].die-m*(vx*p[i].ax+vy*p[i].ay) : p[i].die);
				linear=A<0 && U>0 ? -U/A : INFINITY;
				/* Counterfactual conservative-total-energy FE bound. The
				 * actual RK stages integrate Udot; do not confuse the two. */
				if(sedov_phase1_on() && U>0){
					double B=.5*m*(p[i].ax*p[i].ax+p[i].ay*p[i].ay);
					if(B>0){ double d=sqrt(A*A+4*B*U); compatible=A>=0?(A+d)/(2*B):2*U/(d-A); }
					else compatible=linear;
				}
			}
			fprintf(out,"%d\t%.17g\t%s\t%.17g\t%d\t%zu\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",
				gfs_rk4_context_step,gfs_rk4_context_time,stage,(double)h,rhs_valid,(size_t)PINDX((treevorork4particletype*)(p+i)),
				(double)p[i].x,(double)p[i].y,m,V,(double)p[i].den,(double)p[i].pressure,U,vx,vy,(double)p[i].ax,(double)p[i].ay,(double)p[i].die,A,U+.5*m*(vx*vx+vy*vy),linear,compatible);
		}
	}
	if(audit) fflush(out);
#ifdef USE_CUDA
	if(geom_audit && GAS_GPU_ENABLED(simpar)){
		double sweep_rate=rhs_valid?gpu_varpress_geom_max_rate():NAN;
		long long sweep_id=rhs_valid?gpu_varpress_geom_max_id():-1;
		fprintf(stderr,"[RK4_GEOM_CFL] r=%d step=%d t=%.17g stage=%s h=%.9e Umin=%.9e Vmin=%.9e rate=%.9e hSoverV=%.9e id=%lld\n",
			MYID(simpar),gfs_rk4_context_step,gfs_rk4_context_time,stage,(double)h,
			stage_U_min,stage_V_min,sweep_rate,(double)h*sweep_rate,sweep_id);
	}
#endif
	if(strict){
		int global_bad=0;
		MPI_Allreduce(&bad,&global_bad,1,MPI_INT,MPI_SUM,MPI_COMM(simpar));
		if(global_bad){
			if(save_failure){
				gfs_rk4_failure_snapshot(simpar,gfs_rk4_saved_start,gfs_rk4_saved_count,"start",(postype)gfs_rk4_saved_dtold,gfs_rk4_saved_dtold);
				gfs_rk4_failure_snapshot(simpar,p,VORO_NP(simpar),"failed",h,GAS_dtold(simpar));
			}
			fflush(stderr); MPI_Abort(MPI_COMM(simpar),92);
		}
	}
}

static void gfs_rk4_stage_diagnostic_profiled(SimParameters *simpar,
        const char *stage, postype h, int rhs_valid, double *elapsed){
    double start=MPI_Wtime();
    gfs_rk4_stage_diagnostic(simpar,stage,h,rhs_valid);
    *elapsed+=MPI_Wtime()-start;
}

#ifdef USE_CUDA
/* Optional scalar-only trace of the already MPI-reduced CFL proposal at each
 * RK4 force stage. It avoids scanning per-cell limiter arrays and is off by
 * default. stdout is flushed by the existing per-four-call GPU progress line. */
static void gfs_rk4_cfl_trace(SimParameters *simpar,const char *stage,int attempt,
        postype proposal_dt,postype trial_h){
    static int checked=0,enabled=0;
    if(!checked){
        const char *s=getenv("GFS_RK4_CFL_TRACE");
        enabled=s && strcmp(s,"1")==0;
        checked=1;
    }
    if(!enabled || MYID(simpar)!=0)return;
    printf("[RK4_CFL] step=%d t_start=%.17g attempt=%d stage=%s proposal_dt=%.9e trial_h=%.9e\n",
        gfs_rk4_context_step,gfs_rk4_context_time,attempt,stage,
        (double)proposal_dt,(double)trial_h);
}
#endif

#include "gfs_hydro_mode_native.inc"

#include "gfs_ssprk3.inc"
#include "gfs_rk4_transaction.inc"
#include "gfs_thermal64_native.inc"
#include "gfs_rk4_direct_u.inc"
#include "gfs_moment_native.inc"
#include "gfs_dg_native.inc"
#include "gfs_wall_events.inc"
#include "gfs_kdk_fixedpoly_drift.inc"

double exam2d_vph_rk4_int_blend(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype)),
		void (*postStage)(SimParameters *)
		){
    (void)gfs_native_hydro_mode(simpar);
	double _rk4_profile_begin = MPI_Wtime();
    const int native_weight_active=gfs_weight_native_active();
    static int native_team_reported=0;
    if(!native_team_reported){
        native_team_reported=1;
#ifdef _OPENMP
#pragma omp parallel
        {
#pragma omp single
            fprintf(stderr,"[NATIVE_U64_OPENMP] actual_team=%d max_threads=%d\n",omp_get_num_threads(),omp_get_max_threads());
        }
#else
        fprintf(stderr,"[NATIVE_U64_OPENMP] actual_team=1 OpenMP_disabled\n");
#endif
    }
    const char *native_weight_rhs=getenv("GFS_WEIGHT_NATIVE_RHS_ONLY");
    const char *only_weight=getenv("GFS_WALL_RHS_PROBE_ONLY");
    const char *weight_blocked[]={"GFS_KEPLER_CIRCLE_EVENTS","GFS_KEPLER_CIRCLE_RHS_ONLY",
        "GFS_THERMAL64","GFS_RK4_DIRECT_U","GFS_RK4_TRANSACTION","GFS_SSPRK3",
        "GFS_MOMENT_INIT_ONLY","GFS_DG_PROJECT_ONLY","GFS_W2_LINEAR","GFS_DYN_W2",
        "GFS_GPU_KEEP_RETRY_ALLOCATION"};
    int weight_incompatible=0;
    for(size_t wb=0;wb<sizeof(weight_blocked)/sizeof(weight_blocked[0]);wb++){
        const char *value=getenv(weight_blocked[wb]);if(value&&atoi(value)>0)weight_incompatible=1;
    }
    const char *native_weight_rk4=getenv("GFS_WEIGHT_NATIVE_RK4_VALIDATE");
    const char *weight_wall=getenv("GFS_KEPLER_WALL_EVENTS");
    const char *weight_maxdt=getenv("GFS_DIAG_DT_MAX");
    const char *w0_long_env=getenv("GFS_NATIVE_U64_W0_EVOLVE");
    int frozen_w0_long=w0_long_env && !strcmp(w0_long_env,"1") && !native_weight_active;
    int bounded_weight_rk4=native_weight_rk4 && !strcmp(native_weight_rk4,"1") &&
        weight_maxdt && atof(weight_maxdt)>0 && atof(weight_maxdt)<=1.e-4;
    int weight_rk4=(bounded_weight_rk4 || frozen_w0_long) &&
        weight_wall && !strcmp(weight_wall,"1") &&
        (!only_weight || atoi(only_weight)==0) && (!native_weight_rhs || atoi(native_weight_rhs)==0);
    static int u64_audit_every=0;
    if(!u64_audit_every){
        const char *value=getenv("GFS_U64_AUDIT_EVERY");char *end=NULL;
        long requested=value?strtol(value,&end,10):1;
        if(requested<1 || requested>1000000 || (value && (!end || *end))){
            fprintf(stderr,"[U64_AUDIT] invalid audit output interval\n");MPI_Abort(MPI_COMM(simpar),99);
        }
        u64_audit_every=(int)requested;
    }
    int weight_k1=native_weight_rhs && !strcmp(native_weight_rhs,"1") && only_weight && !strcmp(only_weight,"1");
    /* Qualification only: periodic K1 may be inspected, never advanced by
     * this gate. Keep production/bounded RK4's wall contract unchanged. */
    const char *periodic_rhs_env=getenv("GFS_WEIGHT_PERIODIC_RHS_ONLY");
    int periodic_weight_k1=periodic_rhs_env && !strcmp(periodic_rhs_env,"1") &&
        weight_k1 && postStage==periodic_postStage_blend &&
        (!weight_wall || !strcmp(weight_wall,"0"));
    if(periodic_rhs_env && strcmp(periodic_rhs_env,"0") && !periodic_weight_k1){
        fprintf(stderr,"[WEIGHT_PERIODIC_RHS] requires periodic K1-only, no wall events\n");
        MPI_Abort(MPI_COMM(simpar),99);
    }
    if((!weight_k1 && !weight_rk4) ||
       weight_incompatible ||
       NID(simpar)!=1 || (!periodic_weight_k1 && postStage!=fixed_polygon_postStage_blend) || GAS_Kappa(simpar)!=0 ||
       GAS_AVMODE(simpar)!=5 || GAS_FCENTROID(simpar)!=0 || GAS_XSPHEPS(simpar)!=0 ||
       !GAS_GPU_ENABLED(simpar)){
        fprintf(stderr,"[WEIGHT_NATIVE] require explicit K1 or bounded RK4 qualification; no production weight evolution\n");MPI_Abort(MPI_COMM(simpar),99);
    }

#ifdef USE_CUDA
    gfs_circle_rhs_attested=0;
    gfs_circle_events_attested=0;
    if(gfs_circle_events_mode()){
        const char *only=getenv("GFS_WALL_RHS_PROBE_ONLY");
        const char *probe=getenv("GFS_KEPLER_CIRCLE_RHS_ONLY");
        const char *events=getenv("GFS_KEPLER_WALL_EVENTS");
        int incompatible=(only && atoi(only)>0)||(probe && atoi(probe)>0);
        const char *blocked[]={"GFS_SSPRK3","GFS_DG_PROJECT_ONLY","GFS_MOMENT_INIT_ONLY",
            "GFS_RK4_TRANSACTION","GFS_THERMAL64","GFS_RK4_DIRECT_U",
            "GFS_W2_LINEAR","GFS_DYN_W2"};
        for(size_t k=0;k<sizeof(blocked)/sizeof(blocked[0]);k++){
            const char *value=getenv(blocked[k]);if(value && atoi(value)>0)incompatible=1;
        }
        if(incompatible || !events || strcmp(events,"1") || NID(simpar)!=1 ||
           postStage!=fixed_polygon_postStage_blend){
            fprintf(stderr,"[CIRCLE_EVENTS_GUARD] requires actual one-rank native RK4 wall transaction without integrator overrides or probe mode\n");
            MPI_Abort(MPI_COMM(simpar),99);
        }
        gfs_circle_events_attested=1;
    }
    const char *circle_probe_mode=getenv("GFS_KEPLER_CIRCLE_RHS_ONLY");
    if(circle_probe_mode && strcmp(circle_probe_mode,"1")==0){
        const char *only=getenv("GFS_WALL_RHS_PROBE_ONLY");
        const char *events=getenv("GFS_KEPLER_WALL_EVENTS");
        int incompatible=0;
        const char *blocked[]={"GFS_SSPRK3","GFS_DG_PROJECT_ONLY","GFS_MOMENT_INIT_ONLY",
            "GFS_RK4_TRANSACTION","GFS_THERMAL64","GFS_RK4_DIRECT_U",
            "GFS_W2_LINEAR","GFS_DYN_W2"};
        for(size_t k=0;k<sizeof(blocked)/sizeof(blocked[0]);k++){
            const char *value=getenv(blocked[k]);if(value && atoi(value)>0)incompatible=1;
        }
        if(!only || strcmp(only,"1") || !events || strcmp(events,"1") ||
           NID(simpar)!=1 || postStage!=fixed_polygon_postStage_blend || incompatible){
            fprintf(stderr,"[CIRCLE_RHS_GUARD] requires actual one-rank native RK4 K1-only path, no integrator overrides\n");
            MPI_Abort(MPI_COMM(simpar),99);
        }
        gfs_circle_rhs_attested=1;
    }
#endif

#ifdef USE_CUDA
	gfs_t64_dispatch_guard(simpar);
#else
	if(gfs_thermal64_requested()) { fprintf(stderr,"[THERMAL64] native CUDA build required\n"); MPI_Abort(MPI_COMM(simpar),99); }
#endif
	const char *dg_project=getenv("GFS_DG_PROJECT_ONLY");
	if(dg_project && atoi(dg_project)>0){
#ifdef USE_CUDA
		gfs_dg_projection_gate(simpar,paddingAllTreeParticles,find2DNeighborBP,
			find2DCellBP,mkLinkedList2D,postStage);
#else
		fprintf(stderr,"[DG_PROJECT] native CUDA build required\n");MPI_Abort(MPI_COMM(simpar),99);
#endif
	}
	const char *moment_init=getenv("GFS_MOMENT_INIT_ONLY");
	if(moment_init && atoi(moment_init)>0){
#ifdef USE_CUDA
		gfs_moment_initial_gate(simpar,paddingAllTreeParticles,find2DNeighborBP,
			find2DCellBP,mkLinkedList2D,postStage);
#else
		fprintf(stderr,"[MOMENT_INIT] native CUDA build required\n");MPI_Abort(MPI_COMM(simpar),99);
#endif
	}
	/* Tagged moment states must never be interpreted as legacy RK scratch. */
	static int moment_payload_checked=0;
	if(!moment_payload_checked && TVORORK4_DDINFO(simpar)[0].n_size==sizeof(treevorostressrk4particletype)){
		treevorostressrk4particletype *check=(void*)VORORK4_TBP(simpar);
		int tagged=0;
		for(ptrdiff_t k=0;k<VORO_NP(simpar);k++)if(gfs_moment_tagged(check+k)){tagged=1;break;}
		if(tagged){fprintf(stderr,"[MOMENT_STATE] no moment evolution mode implemented; refusing legacy integrator\n");MPI_Abort(MPI_COMM(simpar),99);}
		moment_payload_checked=1;
	}
	const char *ssp=getenv("GFS_SSPRK3");
	if(ssp && atoi(ssp)>0){
#ifdef USE_CUDA
		return gfs_ssprk3_step(simpar,paddingAllTreeParticles,measureW2,
			find2DNeighborBP,find2DCellBP,targetBP,mkLinkedList2D,postStage);
#else
		fprintf(stderr,"[SSPRK3] candidate requires native CUDA build\n");MPI_Abort(MPI_COMM(simpar),99);
#endif
	}
	/* All array indexing uses treevorostressrk4particletype* (sbp) for correct
	   stride when particles are stress-sized.  Common fields (x, y, vx, vy,
	   rk4, VoroQ, etc.) are at the same offsets in both struct types. */
	treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	postype xmin,ymin,xmax,ymax,OrderOfAccuracy;
	postype Courant = GAS_COURANT(simpar);
	postype Gamma = GAS_GAMMA(simpar);
	int av_mode = GAS_AVMODE(simpar);
	postype xsph_eps = GAS_XSPHEPS(simpar);
#ifdef USE_CUDA
	int thermal64 = gfs_t64_initialize(simpar,paddingAllTreeParticles,find2DNeighborBP,
		find2DCellBP,mkLinkedList2D);
#else
	int thermal64 = 0;
#endif
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	postype halo_width = gfs_kepler_halo_width(cellsize);
	static int kepler_blend_halo_banner = 0;
	if(!kepler_blend_halo_banner && MYID(simpar) == 0){
		fprintf(stderr, "[KEPLER_HALO] blend cells=%.6g cellsize=%.9g width=%.9g\n",
			cellsize > 0 ? (double)(halo_width / cellsize) : 1.0,
			(double)cellsize, (double)halo_width);
		kepler_blend_halo_banner = 1;
	}
	xmin = Xmin_HydroExam(simpar)-halo_width;
	ymin = Ymin_HydroExam(simpar)-halo_width;
	xmax = Xmax_HydroExam(simpar)+halo_width;
	ymax = Ymax_HydroExam(simpar)+halo_width;

	OrderOfAccuracy = VoroAccuracyOrder(simpar);

	int nx,ny;
	nx = NX(simpar);
	ny = NY(simpar);

	int i;
	postype Dtime=0,dt;
#ifdef USE_CUDA
	postype k1_gpu_dt=0;
#endif
	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;

	for(i=0;i<VORO_NP(simpar);i++) {
		sbp[i].w2old = sbp[i].w2;
		sbp[i].rk4.w2backup = sbp[i].w2;
	}

	/* GFS_DUAL_ENERGY: give every particle an entropy on the first call.
	 * The KH/Kepler IC leaves stress.K = 0. */
	{
		static int de_k_init = 0;
		if(!de_k_init && gfs_dual_energy_eta() > 0){
			int nk = 0;
			for(i=0;i<VORO_NP(simpar);i++){
				if(sbp[i].stress.K > 0) continue;
				if(sbp[i].den > 0 && sbp[i].pressure > 0){
					sbp[i].stress.K = sbp[i].pressure / pow((double)sbp[i].den, (double)Gamma);
					nk++;
				}
			}
			if(MYID(simpar) == 0)
				fprintf(stderr, "[DUALE] eta=%g K set from P/rho^gamma on %d particles of rank 0\n",
						gfs_dual_energy_eta(), nk);
			de_k_init = 1;
		}
	}

	/* Reset vsig_max at start */
	if(av_mode >= 1){
		for(i=0;i<VORO_NP(simpar);i++)
			sbp[i].stress.vsig_max = 0;
	}

	/* Revision 4 defensive init: first-call guarantee that CD10 state
	 * fields (divv_old, alpha_cd) are not garbage, regardless of
	 * allocator behaviour.  my_malloc may or may not zero-init; this
	 * removes the dependency. */
	{
		static int first_call = 1;
		if(first_call && av_mode >= 1){
			postype cd_amin_init = GAS_CDAMIN(simpar);
			for(i=0;i<VORO_NP(simpar);i++){
				sbp[i].stress.divv_old = 0;
				sbp[i].stress.alpha_cd = cd_amin_init;
			}
			first_call = 0;
		}
	}

	double _t0, _t_update=0, _t_force=0, _t_post=0, _t_fin=0;
	double _t_stage_diag=0;
	double _t_last_end=_rk4_profile_begin;
	double _t_gap_prelude=0, _t_gap_after_update=0;
	double _t_gap_after_force=0, _t_gap_after_post=0;

	{
		/* av_mode 5 / kappa guard, and clear any w2 the IC or a restart
		 * already set from the old kappa (CPU and GPU both read w2 here). */
		static int kg_done = 0;
		if(!kg_done){
			kg_done = 1;
			gfs_kappa_guard(simpar, "RK4 start");
			if(GAS_AVMODE(simpar) == 5 && GAS_Kappa(simpar) == 0){
				int nz = 0;
				for(i=0;i<VORO_NP(simpar);i++){
					if(sbp[i].w2 != 0 || sbp[i].w2old != 0 || sbp[i].rk4.w2backup != 0) nz++;
					sbp[i].w2 = 0; sbp[i].w2old = 0; sbp[i].rk4.w2backup = 0;
				}
				if(nz > 0)
					fprintf(stderr, "[KAPPA_GUARD] r%d: cleared nonzero w2 on %d particles (av_mode=5, kappa=0)\n", MYID(simpar), nz);
			}
		}
	}
	/* GFS_W2_LINEAR (default off): one Wdot per particle for this step. */
	int w2lin = gfs_w2lin_on() && GAS_Kappa(simpar) > 0 && !sedov_lagvol_on();
	{
		static int wl_banner = 0;
		if(!wl_banner && gfs_w2lin_on() && MYID(simpar) == 0){
			fprintf(stderr, "[W2LIN] GFS_W2_LINEAR=1: active=%d (kappa>0, no lagvol). W = W_n + c Dt Wdot in stages, exact weight term in the face speed\n", w2lin);
			wl_banner = 1;
		}
	}
	gfs_w2lin_active = w2lin;
	if(w2lin) gfs_w2lin_start(simpar, sbp, VORO_NP(simpar), targetBP, Lx, Ly);
	/* GFS_DYN_W2 (default off): scheme 3, see gfs_dynw2_on. */
	int dynw2 = gfs_dynw2_on() && av_mode == 5 && GAS_Kappa(simpar) == 0
		&& NID(simpar) == 1 && !w2lin && !sedov_lagvol_on();
#ifdef USE_CUDA
	if(GAS_GPU_ENABLED(simpar)) dynw2 = 0;   /* CPU only */
#endif
	{
		static int dw_banner = 0;
		if(!dw_banner && gfs_dynw2_on() && MYID(simpar) == 0){
			fprintf(stderr, "[DYNW2] GFS_DYN_W2=1: active=%d (needs av_mode 5, kappa 0, 1 rank, CPU, no lagvol/W2_LINEAR) ratio=%g px=%g mid=%d delta=%g barrier=%g\n",
				dynw2, gfs_env_d("GFS_DYN_W2_RATIO", 100.0), gfs_env_d("GFS_DYN_W2_PX", 100.0),
				(int)gfs_env_d("GFS_DYN_W2_MID", 0), gfs_env_d("GFS_DYN_W2_DELTA", 0.2),
				gfs_env_d("GFS_DYN_W2_BARRIER", 1000.0));
			dw_banner = 1;
		}
	}
	gfs_dynw2_active = dynw2;
	double dyn_dtlim = 1e30; int dyn_bound = 0;
	if(dynw2) dyn_step_reset();
    int direct_u=gfs_rk4_direct_u_on(simpar);
    if(direct_u){
        for(i=0;i<VORO_NP(simpar);i++) sbp[i].stress.E_inv_xx=(double)sbp[i].ie;
    }
#ifdef USE_CUDA
    GfsRK4Transaction tx;
    gfs_rk4_tx_begin(simpar,&tx);
    if(thermal64 && !tx.on){ fprintf(stderr,"[THERMAL64] transactional RK4 gate is required\n"); MPI_Abort(MPI_COMM(simpar),99); }
    if(tx.on && postStage!=periodic_postStage_blend) MPI_Abort(MPI_COMM(simpar),99);
    double weight_store_signed=0,weight_store_abs=0;
    GfsWallEventStep wall;
    gfs_wall_begin(simpar,&wall,postStage);
gfs_rk4_trial_restart:
    weight_store_signed=0;weight_store_abs=0;
    gfs_wall_restart(&wall);
    if(tx.on){
        gfs_rk4_step_ceiling=tx.ceiling;
        gpu_geometry_trial_begin();
        if(!gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;
    }
#endif
	if(gfs_eaud_on()) gfs_eaud_start(sbp, VORO_NP(simpar), targetBP, Lx, Ly);
	/* === K1 evaluation === */
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k1_input",0,0,&_t_stage_diag);
	_t0 = MPI_Wtime(); _t_gap_prelude += _t0 - _t_last_end;
	updateDenW2Pressure2DBlend(simpar, xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles, find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, 1);
	_t_last_end = MPI_Wtime(); _t_update += _t_last_end - _t0;
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORO_BASICCELL(simpar)=NULL;if(!gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;}
#endif
	dyn_stage_cur = 0;
	if(gfs_vaud_on()) vaud_close(simpar, sbp, VORO_NP(simpar), targetBP, Lx, Ly);
	/* GFS_ENTROPY_SWITCH / GFS_HALF_LIMIT: remember ie_n and V_n at the
	 * start of the step. Stage arithmetic never touches these fields. */
	gfs_es_config();
	int gfs_es_step = (gfs_es_on || gfs_half_on) && av_mode != 4
		&& GAS_ENTROPY_MODE(simpar) != 1;
	{
		static int es_banner = 0;
		if(!es_banner && (gfs_es_on || gfs_half_on) && MYID(simpar) == 0){
			fprintf(stderr, "[ESW] entropy_switch=%d coef=%g half_limit=%d active=%d (off for av_mode 4 / entropy_mode 1)\n",
					gfs_es_on, gfs_es_coef, gfs_half_on, gfs_es_step);
			es_banner = 1;
		}
		static int lr_banner = 0;
		if(!lr_banner && gfs_laguerre_rotation_on() && MYID(simpar) == 0){
			fprintf(stderr, "[LAGROT] GFS_LAGUERRE_ROTATION=1: face-rotation correction on Laguerre faces (anchor fact1 = (1+(w2i-w2j)/d^2)/2)\n");
			lr_banner = 1;
		}
	}
	if(gfs_es_step){
		sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
		for(i=0;i<VORO_NP(simpar);i++){
			GFS_ES_IE0(sbp[i]) = sbp[i].ie;
			GFS_ES_V0(sbp[i])  = sbp[i].volume;
		}
	}
	_t0 = MPI_Wtime(); _t_gap_after_update += _t0 - _t_last_end;
#if defined(USE_CUDA) && defined(GPU_VALIDATE)
	if (GAS_GPU_ENABLED(simpar))
		Dtime = getAccVoro2DBlend_GPU_validate(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#elif defined(USE_CUDA)
	if (GAS_GPU_ENABLED(simpar))
		Dtime = getAccVoro2DBlend_GPU(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#endif
	Dtime = getAccVoro2DBlend(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	_t_last_end = MPI_Wtime(); _t_force += _t_last_end - _t0;
#ifdef USE_CUDA
	k1_gpu_dt=Dtime;
#endif
#ifdef USE_CUDA
    if(wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;if(!gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;}
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;}
#endif

	{
		postype dtk = kepler_dt_limit(simpar, VORORK4_TBP(simpar),
				TVORORK4_DDINFO(simpar)[0].n_size, VORO_NP(simpar));
		if(dtk < Dtime) Dtime = dtk;
	}
	if(dynw2) dyn_dtlim = dyn_dtlim_last;
	if(dynw2 && dyn_dtlim < Dtime){ Dtime = dyn_dtlim; dyn_bound = 1; }
#ifdef USE_CUDA
    if(tx.on) Dtime*=tx.factor; /* scale the fresh candidate, not the retry ceiling */
#endif
	if(gfs_rk4_step_ceiling > 0 && Dtime > gfs_rk4_step_ceiling)
		Dtime = (postype)gfs_rk4_step_ceiling;

#ifdef USE_CUDA
    if(tx.on){
        if(!gfs_rk4_tx_bound(simpar,&tx,Dtime,Dtime)) goto gfs_rk4_trial_rejected;
    }
#endif
	clamp_dK_rate_limiter(simpar, Dtime);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;
#endif
#ifdef USE_CUDA
    gfs_rk4_cfl_trace(simpar,"K1",wall.on?wall.tries+1:(tx.on?tx.attempt+1:1),k1_gpu_dt,Dtime);
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k1_rhs",Dtime,1,&_t_stage_diag);
#ifdef USE_CUDA
    /* Diagnostic-only local extension probe. Serialize the computed K1
     * arrays and stop before any position predictor or accepted evolution. */
    const char *wall_rhs_probe=getenv("GFS_WALL_RHS_PROBE_ONLY");
    if(wall_rhs_probe && strcmp(wall_rhs_probe,"1")==0){
        if(NID(simpar)!=1 || (!periodic_weight_k1 && postStage!=fixed_polygon_postStage_blend) ||
           GAS_AVMODE(simpar)!=5 || GAS_Kappa(simpar)!=0 ||
           !GAS_GPU_ENABLED(simpar) || !gpu_varpress_w0_enabled() ||
           tx.on || thermal64 || w2lin || dynw2){
            fprintf(stderr,"[WALL_RHS_PROBE] unsupported native probe contract\n");MPI_Abort(MPI_COMM(simpar),99);
        }
        gfs_rk4_failure_snapshot(simpar,VORORK4_TBP(simpar),VORO_NP(simpar),
            "wall_rhs_probe",Dtime,GAS_dtold(simpar));
        fprintf(stderr,"[WALL_RHS_PROBE] computed K1 for all %td owned sites; diagnostic only, no accepted evolution\n",VORO_NP(simpar));
        fflush(stderr);exit(0);
    }
#endif
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	/* Resolve process-constant settings on this rank's calling thread before
	 * entering the per-cell OpenMP loops.  sedov_phase1_on() and kepler_accel()
	 * use legacy non-atomic first-call caches. */
	if(VORO_NP(simpar) > 0){
		postype warm_gx = 0, warm_gy = 0;
		(void)sedov_phase1_on();
		(void)gfs_thermal64_requested();
		kepler_accel(sbp[0].x, sbp[0].y, &warm_gx, &warm_gy);
	}
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].rk4.k1x  = (sbp[i].vx + xsph_eps*sbp[i].stress.v_smooth_x)*Dtime;
		sbp[i].rk4.k1y  = (sbp[i].vy + xsph_eps*sbp[i].stress.v_smooth_y)*Dtime;
		{
			/* Central mass at the stage position (EUNHA_IC=kepler only).
			 * It enters v only. phase1_ie_stage uses the hydro ax, ay. */
			postype gx = 0, gy = 0;
			kepler_accel(sbp[i].x, sbp[i].y, &gx, &gy);
			sbp[i].rk4.k1vx = (sbp[i].ax + GAS_ACCX(simpar) + gx)*Dtime;
			sbp[i].rk4.k1vy = (sbp[i].ay + GAS_ACCY(simpar) + gy)*Dtime;
		}
		sbp[i].rk4.k1ie = phase1_ie_stage(sbp+i, Dtime);
		sbp[i].rk4.k1K  = sbp[i].stress.dK*Dtime;
        if(native_weight_active){
            sbp[i].weight_rk4.k1W=(sbp[i].weight.pi/sbp[i].weight.inertia)*Dtime;
            sbp[i].weight_rk4.k1pi=sbp[i].weight_rk4.k4pi*Dtime;
        }
	}
	if(gfs_eaud_on()) gfs_eaud_stage(sbp, VORO_NP(simpar), targetBP, Lx, Ly, Dtime, 1.0/6.0);
#ifdef USE_CUDA
    gfs_wall_pressure_stage(simpar,&wall,Dtime,1.0/6.0);
#endif
	if(gfs_vaud_on()) vaud_stage(sbp, VORO_NP(simpar), Dtime*(1.0/6.0));

	/* === K2 evaluation === */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:weight_store_signed,weight_store_abs)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].x  += sbp[i].rk4.k1x*0.5;
        if(native_weight_active){sbp[i].weight.W+=.5*sbp[i].weight_rk4.k1W;sbp[i].weight.pi+=.5*sbp[i].weight_rk4.k1pi;}
		sbp[i].y  += sbp[i].rk4.k1y*0.5;
		sbp[i].vx += sbp[i].rk4.k1vx*0.5;
		sbp[i].vy += sbp[i].rk4.k1vy*0.5;
		if(thermal64){ GFS_T64_U(sbp[i])=GFS_T64_ANCHOR(sbp[i])+0.5*(double)sbp[i].rk4.k1ie; sbp[i].ie=(float)GFS_T64_U(sbp[i]); }
		else if(direct_u) sbp[i].ie=sbp[i].stress.E_inv_xx+0.5*sbp[i].rk4.k1ie;
        else {long double weight_exact=(long double)sbp[i].weight_thermal.U+sbp[i].rk4.k1ie*0.5;sbp[i].weight_thermal.U += sbp[i].rk4.k1ie*0.5;sbp[i].ie=(float)sbp[i].weight_thermal.U; double error=sbp[i].weight_thermal.U-weight_exact;weight_store_signed+=error;weight_store_abs+=fabs(error);}
		sbp[i].stress.K += sbp[i].rk4.k1K*0.5;
	}
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;
#endif
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k2_input",Dtime,0,&_t_stage_diag);
	_t0 = MPI_Wtime(); _t_gap_after_force += _t0 - _t_last_end;
	postStage(simpar);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	_t_last_end = MPI_Wtime(); _t_post += _t_last_end - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) sbp[i].w2 = sbp[i].rk4.w2backup;
	if(w2lin) gfs_w2lin_set(sbp, VORO_NP(simpar), (postype)0.5*Dtime);
	if(dynw2) gfs_dynw2_set(sbp, VORO_NP(simpar), (postype)0.5*Dtime, 0);
	if(av_mode >= 1)
		for(i=0;i<VORO_NP(simpar);i++) sbp[i].stress.vsig_max = 0;
	_t0 = MPI_Wtime(); _t_gap_after_post += _t0 - _t_last_end;
	updateDenW2Pressure2DBlend(simpar, xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles, find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	_t_last_end = MPI_Wtime(); _t_update += _t_last_end - _t0;
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORO_BASICCELL(simpar)=NULL;if(!gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;}
#endif
	dyn_stage_cur = 1;
	_t0 = MPI_Wtime(); _t_gap_after_update += _t0 - _t_last_end;
#if defined(USE_CUDA) && defined(GPU_VALIDATE)
	if (GAS_GPU_ENABLED(simpar))
		dt = getAccVoro2DBlend_GPU_validate(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#elif defined(USE_CUDA)
	if (GAS_GPU_ENABLED(simpar))
		dt = getAccVoro2DBlend_GPU(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#endif
	dt = getAccVoro2DBlend(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	_t_last_end = MPI_Wtime(); _t_force += _t_last_end - _t0;
#ifdef USE_CUDA
    gfs_rk4_cfl_trace(simpar,"K2",wall.on?wall.tries+1:(tx.on?tx.attempt+1:1),dt,Dtime);
    if(native_weight_active && dt<Dtime*(1.-64.*DBL_EPSILON)){
        wall.reason="weight_stage_CFL";wall.ceiling=.5*fmin(Dtime,dt);wall.search=0;
        goto gfs_wall_trial_rejected;
    }
#endif
#ifdef USE_CUDA
    if(wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;if(!gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;}
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;}
#endif
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_bound(simpar,&tx,Dtime,dt)) goto gfs_rk4_trial_rejected;
#endif

	clamp_dK_rate_limiter(simpar, Dtime);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k2_rhs",Dtime,1,&_t_stage_diag);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].rk4.k2x  = (sbp[i].vx + xsph_eps*sbp[i].stress.v_smooth_x)*Dtime;
		sbp[i].rk4.k2y  = (sbp[i].vy + xsph_eps*sbp[i].stress.v_smooth_y)*Dtime;
		{
			/* Central mass at the stage position (EUNHA_IC=kepler only).
			 * It enters v only. phase1_ie_stage uses the hydro ax, ay. */
			postype gx = 0, gy = 0;
			kepler_accel(sbp[i].x, sbp[i].y, &gx, &gy);
			sbp[i].rk4.k2vx = (sbp[i].ax + GAS_ACCX(simpar) + gx)*Dtime;
			sbp[i].rk4.k2vy = (sbp[i].ay + GAS_ACCY(simpar) + gy)*Dtime;
		}
		sbp[i].rk4.k2ie = phase1_ie_stage(sbp+i, Dtime);
		sbp[i].rk4.k2K  = sbp[i].stress.dK*Dtime;
        if(native_weight_active){
            sbp[i].weight_rk4.k2W=(sbp[i].weight.pi/sbp[i].weight.inertia)*Dtime;
            sbp[i].weight_rk4.k2pi=sbp[i].weight_rk4.k4pi*Dtime;
        }
	}
	if(gfs_eaud_on()) gfs_eaud_stage(sbp, VORO_NP(simpar), targetBP, Lx, Ly, Dtime, 2.0/6.0);
#ifdef USE_CUDA
    gfs_wall_pressure_stage(simpar,&wall,Dtime,2.0/6.0);
    /* Test-only transient K2 failure after native state, energy and wall-stage
     * ledgers have changed. Retry the same valid h, as for the existing
     * completed-trial verification rejection. This does not change the
     * halving policy for actual geometry/RHS failures. */
    if(wall.circle){
        static int configured=0,wanted=0,done=0;
        if(!configured){
            const char *value=getenv("GFS_CIRCLE_FORCE_K2_REJECT_ONCE");
            wanted=value && strcmp(value,"1")==0;configured=1;
        }
        if(wanted && !done){
            done=1;wall.reason="circle_verification_stage_K2";wall.ceiling=Dtime;
            fprintf(stderr,"[CIRCLE_TEST_STAGE_REJECT] step=%d t_start=%.17g stage=K2 h=%.17g retry_same_valid_h=1\n",
                gfs_rk4_context_step,gfs_rk4_context_time,(double)Dtime);
            goto gfs_wall_trial_rejected;
        }
    }
#endif
	if(gfs_vaud_on()) vaud_stage(sbp, VORO_NP(simpar), Dtime*(2.0/6.0));

	/* === K3 evaluation === */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:weight_store_signed,weight_store_abs)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].x  += (sbp[i].rk4.k2x -sbp[i].rk4.k1x )*0.5;
        if(native_weight_active){sbp[i].weight.W+=.5*(sbp[i].weight_rk4.k2W-sbp[i].weight_rk4.k1W);sbp[i].weight.pi+=.5*(sbp[i].weight_rk4.k2pi-sbp[i].weight_rk4.k1pi);}
		sbp[i].y  += (sbp[i].rk4.k2y -sbp[i].rk4.k1y )*0.5;
		sbp[i].vx += (sbp[i].rk4.k2vx-sbp[i].rk4.k1vx)*0.5;
		sbp[i].vy += (sbp[i].rk4.k2vy-sbp[i].rk4.k1vy)*0.5;
		if(thermal64){ GFS_T64_U(sbp[i])=GFS_T64_ANCHOR(sbp[i])+0.5*(double)sbp[i].rk4.k2ie; sbp[i].ie=(float)GFS_T64_U(sbp[i]); }
		else if(direct_u) sbp[i].ie=sbp[i].stress.E_inv_xx+0.5*sbp[i].rk4.k2ie;
        else {long double weight_exact=(long double)sbp[i].weight_thermal.U+(sbp[i].rk4.k2ie-sbp[i].rk4.k1ie)*0.5;sbp[i].weight_thermal.U += (sbp[i].rk4.k2ie-sbp[i].rk4.k1ie)*0.5;sbp[i].ie=(float)sbp[i].weight_thermal.U; double error=sbp[i].weight_thermal.U-weight_exact;weight_store_signed+=error;weight_store_abs+=fabs(error);}
		sbp[i].stress.K += (sbp[i].rk4.k2K-sbp[i].rk4.k1K)*0.5;
	}
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;
#endif
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k3_input",Dtime,0,&_t_stage_diag);
	_t0 = MPI_Wtime(); _t_gap_after_force += _t0 - _t_last_end;
	postStage(simpar);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	_t_last_end = MPI_Wtime(); _t_post += _t_last_end - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) sbp[i].w2 = sbp[i].rk4.w2backup;
	if(w2lin) gfs_w2lin_set(sbp, VORO_NP(simpar), (postype)0.5*Dtime);
	if(dynw2) gfs_dynw2_set(sbp, VORO_NP(simpar), (postype)0.5*Dtime, 1);
	if(av_mode >= 1)
		for(i=0;i<VORO_NP(simpar);i++) sbp[i].stress.vsig_max = 0;
	_t0 = MPI_Wtime(); _t_gap_after_post += _t0 - _t_last_end;
	updateDenW2Pressure2DBlend(simpar, xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles, find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	_t_last_end = MPI_Wtime(); _t_update += _t_last_end - _t0;
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORO_BASICCELL(simpar)=NULL;if(!gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;}
#endif
	dyn_stage_cur = 2;
	_t0 = MPI_Wtime(); _t_gap_after_update += _t0 - _t_last_end;
#if defined(USE_CUDA) && defined(GPU_VALIDATE)
	if (GAS_GPU_ENABLED(simpar))
		dt = getAccVoro2DBlend_GPU_validate(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#elif defined(USE_CUDA)
	if (GAS_GPU_ENABLED(simpar))
		dt = getAccVoro2DBlend_GPU(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#endif
	dt = getAccVoro2DBlend(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	_t_last_end = MPI_Wtime(); _t_force += _t_last_end - _t0;
#ifdef USE_CUDA
    gfs_rk4_cfl_trace(simpar,"K3",wall.on?wall.tries+1:(tx.on?tx.attempt+1:1),dt,Dtime);
    if(native_weight_active && dt<Dtime*(1.-64.*DBL_EPSILON)){
        wall.reason="weight_stage_CFL";wall.ceiling=.5*fmin(Dtime,dt);wall.search=0;
        goto gfs_wall_trial_rejected;
    }
#endif
#ifdef USE_CUDA
    if(wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;if(!gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;}
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;}
#endif
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_bound(simpar,&tx,Dtime,dt)) goto gfs_rk4_trial_rejected;
#endif

	clamp_dK_rate_limiter(simpar, Dtime);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k3_rhs",Dtime,1,&_t_stage_diag);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].rk4.k3x  = (sbp[i].vx + xsph_eps*sbp[i].stress.v_smooth_x)*Dtime;
		sbp[i].rk4.k3y  = (sbp[i].vy + xsph_eps*sbp[i].stress.v_smooth_y)*Dtime;
		{
			/* Central mass at the stage position (EUNHA_IC=kepler only).
			 * It enters v only. phase1_ie_stage uses the hydro ax, ay. */
			postype gx = 0, gy = 0;
			kepler_accel(sbp[i].x, sbp[i].y, &gx, &gy);
			sbp[i].rk4.k3vx = (sbp[i].ax + GAS_ACCX(simpar) + gx)*Dtime;
			sbp[i].rk4.k3vy = (sbp[i].ay + GAS_ACCY(simpar) + gy)*Dtime;
		}
		sbp[i].rk4.k3ie = phase1_ie_stage(sbp+i, Dtime);
		sbp[i].rk4.k3K  = sbp[i].stress.dK*Dtime;
        if(native_weight_active){
            sbp[i].weight_rk4.k3W=(sbp[i].weight.pi/sbp[i].weight.inertia)*Dtime;
            sbp[i].weight_rk4.k3pi=sbp[i].weight_rk4.k4pi*Dtime;
        }
	}
	if(gfs_eaud_on()) gfs_eaud_stage(sbp, VORO_NP(simpar), targetBP, Lx, Ly, Dtime, 2.0/6.0);
#ifdef USE_CUDA
    gfs_wall_pressure_stage(simpar,&wall,Dtime,2.0/6.0);
#endif
	if(gfs_vaud_on()) vaud_stage(sbp, VORO_NP(simpar), Dtime*(2.0/6.0));

	/* === K4 evaluation === */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:weight_store_signed,weight_store_abs)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].x  += sbp[i].rk4.k3x  - sbp[i].rk4.k2x*0.5;
        if(native_weight_active){sbp[i].weight.W+=sbp[i].weight_rk4.k3W-.5*sbp[i].weight_rk4.k2W;sbp[i].weight.pi+=sbp[i].weight_rk4.k3pi-.5*sbp[i].weight_rk4.k2pi;}
		sbp[i].y  += sbp[i].rk4.k3y  - sbp[i].rk4.k2y*0.5;
		sbp[i].vx += sbp[i].rk4.k3vx - sbp[i].rk4.k2vx*0.5;
		sbp[i].vy += sbp[i].rk4.k3vy - sbp[i].rk4.k2vy*0.5;
		if(thermal64){ GFS_T64_U(sbp[i])=GFS_T64_ANCHOR(sbp[i])+(double)sbp[i].rk4.k3ie; sbp[i].ie=(float)GFS_T64_U(sbp[i]); }
		else if(direct_u) sbp[i].ie=sbp[i].stress.E_inv_xx+sbp[i].rk4.k3ie;
        else {long double weight_exact=(long double)sbp[i].weight_thermal.U+(sbp[i].rk4.k3ie-sbp[i].rk4.k2ie*0.5);sbp[i].weight_thermal.U += sbp[i].rk4.k3ie - sbp[i].rk4.k2ie*0.5;sbp[i].ie=(float)sbp[i].weight_thermal.U; double error=sbp[i].weight_thermal.U-weight_exact;weight_store_signed+=error;weight_store_abs+=fabs(error);}
		sbp[i].stress.K += sbp[i].rk4.k3K - sbp[i].rk4.k2K*0.5;
	}
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;
#endif
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k4_input",Dtime,0,&_t_stage_diag);
	_t0 = MPI_Wtime(); _t_gap_after_force += _t0 - _t_last_end;
	postStage(simpar);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	_t_last_end = MPI_Wtime(); _t_post += _t_last_end - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) sbp[i].w2 = sbp[i].rk4.w2backup;
	if(w2lin) gfs_w2lin_set(sbp, VORO_NP(simpar), (postype)1.0*Dtime);
	if(dynw2) gfs_dynw2_set(sbp, VORO_NP(simpar), (postype)1.0*Dtime, 2);
	if(av_mode >= 1)
		for(i=0;i<VORO_NP(simpar);i++) sbp[i].stress.vsig_max = 0;
	_t0 = MPI_Wtime(); _t_gap_after_post += _t0 - _t_last_end;
	updateDenW2Pressure2DBlend(simpar, xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles, find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	_t_last_end = MPI_Wtime(); _t_update += _t_last_end - _t0;
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORO_BASICCELL(simpar)=NULL;if(!gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;}
#endif
	dyn_stage_cur = 3;
	_t0 = MPI_Wtime(); _t_gap_after_update += _t0 - _t_last_end;
#if defined(USE_CUDA) && defined(GPU_VALIDATE)
	if (GAS_GPU_ENABLED(simpar))
		dt = getAccVoro2DBlend_GPU_validate(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#elif defined(USE_CUDA)
	if (GAS_GPU_ENABLED(simpar))
		dt = getAccVoro2DBlend_GPU(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#endif
	dt = getAccVoro2DBlend(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	_t_last_end = MPI_Wtime(); _t_force += _t_last_end - _t0;
#ifdef USE_CUDA
    gfs_rk4_cfl_trace(simpar,"K4",wall.on?wall.tries+1:(tx.on?tx.attempt+1:1),dt,Dtime);
    if(native_weight_active && dt<Dtime*(1.-64.*DBL_EPSILON)){
        wall.reason="weight_stage_CFL";wall.ceiling=.5*fmin(Dtime,dt);wall.search=0;
        goto gfs_wall_trial_rejected;
    }
#endif
#ifdef USE_CUDA
    if(wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;if(!gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;}
#endif
#ifdef USE_CUDA
    if(tx.on || wall.on){VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;}
#endif
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_bound(simpar,&tx,Dtime,dt)) goto gfs_rk4_trial_rejected;
#endif

	clamp_dK_rate_limiter(simpar, Dtime);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,1)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"k4_rhs",Dtime,1,&_t_stage_diag);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].rk4.k4x  = (sbp[i].vx + xsph_eps*sbp[i].stress.v_smooth_x)*Dtime;
		sbp[i].rk4.k4y  = (sbp[i].vy + xsph_eps*sbp[i].stress.v_smooth_y)*Dtime;
		{
			/* Central mass at the stage position (EUNHA_IC=kepler only).
			 * It enters v only. phase1_ie_stage uses the hydro ax, ay. */
			postype gx = 0, gy = 0;
			kepler_accel(sbp[i].x, sbp[i].y, &gx, &gy);
			sbp[i].rk4.k4vx = (sbp[i].ax + GAS_ACCX(simpar) + gx)*Dtime;
			sbp[i].rk4.k4vy = (sbp[i].ay + GAS_ACCY(simpar) + gy)*Dtime;
		}
		sbp[i].rk4.k4ie = phase1_ie_stage(sbp+i, Dtime);
		sbp[i].rk4.k4K  = sbp[i].stress.dK*Dtime;
        if(native_weight_active){
            sbp[i].weight_rk4.k4W=(sbp[i].weight.pi/sbp[i].weight.inertia)*Dtime;
            sbp[i].weight_rk4.k4pi=sbp[i].weight_rk4.k4pi*Dtime;
        }
	}
	if(gfs_eaud_on()) gfs_eaud_stage(sbp, VORO_NP(simpar), targetBP, Lx, Ly, Dtime, 1.0/6.0);
#ifdef USE_CUDA
    gfs_wall_pressure_stage(simpar,&wall,Dtime,1.0/6.0);
#endif
	if(gfs_vaud_on()) vaud_stage(sbp, VORO_NP(simpar), Dtime*(1.0/6.0));
	/* The K4 undo arithmetic belongs to the following untracked gap. */

	/* === Undo K4 shift and prepare for final combination === */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:weight_store_signed,weight_store_abs)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].x  -= sbp[i].rk4.k3x;
        if(native_weight_active){sbp[i].weight.W+=-sbp[i].weight_rk4.k3W;sbp[i].weight.pi+=-sbp[i].weight_rk4.k3pi;}
		sbp[i].y  -= sbp[i].rk4.k3y;
		sbp[i].vx -= sbp[i].rk4.k3vx;
		sbp[i].vy -= sbp[i].rk4.k3vy;
		if(thermal64){ GFS_T64_U(sbp[i])=GFS_T64_ANCHOR(sbp[i]); sbp[i].ie=(float)GFS_T64_U(sbp[i]); }
		else if(direct_u) sbp[i].ie=sbp[i].stress.E_inv_xx;
        else {long double weight_exact=(long double)sbp[i].weight_thermal.U-sbp[i].rk4.k3ie;sbp[i].weight_thermal.U -= sbp[i].rk4.k3ie;sbp[i].ie=(float)sbp[i].weight_thermal.U; double error=sbp[i].weight_thermal.U-weight_exact;weight_store_signed+=error;weight_store_abs+=fabs(error);}
		sbp[i].stress.K -= sbp[i].rk4.k3K;
	}
	_t0 = MPI_Wtime(); _t_gap_after_force += _t0 - _t_last_end;
	postStage(simpar);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	_t_last_end = MPI_Wtime(); _t_post += _t_last_end - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) sbp[i].w2 = sbp[i].rk4.w2backup;

	/* === Final RK4 combination === */
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	{
		int entropy_mode = GAS_ENTROPY_MODE(simpar);
		postype K_floor = GAS_K_FLOOR(simpar);
		for(i=0;i<VORO_NP(simpar);i++){
			if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
				sbp[i].x  += (sbp[i].rk4.k1x +2*sbp[i].rk4.k2x +2*sbp[i].rk4.k3x +sbp[i].rk4.k4x )/6.;
                if(native_weight_active){
                    sbp[i].weight.W+=(sbp[i].weight_rk4.k1W+2*sbp[i].weight_rk4.k2W+2*sbp[i].weight_rk4.k3W+sbp[i].weight_rk4.k4W)/6.;
                    sbp[i].weight.pi+=(sbp[i].weight_rk4.k1pi+2*sbp[i].weight_rk4.k2pi+2*sbp[i].weight_rk4.k3pi+sbp[i].weight_rk4.k4pi)/6.;
                }
				sbp[i].y  += (sbp[i].rk4.k1y +2*sbp[i].rk4.k2y +2*sbp[i].rk4.k3y +sbp[i].rk4.k4y )/6.;
				sbp[i].vx += (sbp[i].rk4.k1vx+2*sbp[i].rk4.k2vx+2*sbp[i].rk4.k3vx+sbp[i].rk4.k4vx)/6.;
				sbp[i].vy += (sbp[i].rk4.k1vy+2*sbp[i].rk4.k2vy+2*sbp[i].rk4.k3vy+sbp[i].rk4.k4vy)/6.;
                double u_increment=(sbp[i].rk4.k1ie+2*sbp[i].rk4.k2ie+2*sbp[i].rk4.k3ie+sbp[i].rk4.k4ie)/6.;
                double u_final=sbp[i].weight_thermal.U+u_increment;
#ifdef USE_CUDA
                if(tx.on && tx.diag && !thermal64) sbp[i].stress.E_inv_xy=u_final;
#endif
                if(thermal64){ GFS_T64_U(sbp[i])=u_final; sbp[i].ie=(float)u_final; }
                else if(direct_u) sbp[i].ie=u_final;
                else {long double weight_final_exact=(long double)sbp[i].weight_thermal.U+(long double)u_increment;sbp[i].weight_thermal.U+=u_increment;sbp[i].ie=(float)sbp[i].weight_thermal.U;double error=(double)((long double)sbp[i].weight_thermal.U-weight_final_exact);
                    weight_store_signed+=error;weight_store_abs+=fabs(error);}
				sbp[i].stress.K += (sbp[i].rk4.k1K+2*sbp[i].rk4.k2K+2*sbp[i].rk4.k3K+sbp[i].rk4.k4K)/6.;
			}
		}
	}
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;
#endif
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"final_combination",Dtime,0,&_t_stage_diag);
	postStage(simpar);
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	migrateTreeVorork4Particles(simpar);

	/* Arepo-Laguerre (av_mode=5): optional centroidal steering for
	   mesh regularization.  Nudges each generator toward its Voronoi
	   cell centroid by fraction GAS_FCENTROID, preventing cell
	   degeneracy in strong shear flows (KH).  Safe no-op when
	   GAS_FCENTROID == 0. */
	if(av_mode == 5 && GAS_FCENTROID(simpar) > 0){
		exam2d_centroidShift(simpar, paddingAllTreeParticles,
				find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	}

	/* GFS_W2_LINEAR: end-of-step weights before the volume update. */
	if(w2lin){
		sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
		gfs_w2lin_set(sbp, VORO_NP(simpar), Dtime);
	}
	/* GFS_DYN_W2: W_{n+1} = W_n + Dt (k1 + 2k2 + 2k3 + k4)/6. */
	if(dynw2){
		sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
		gfs_dynw2_set(sbp, VORO_NP(simpar), Dtime, -1);
		gfs_dynw2_report(simpar, Dtime, dyn_dtlim, dyn_bound);
	}
	/* Update volume & density */
	exam2dUpdateVol(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);
#ifdef USE_CUDA
    if(thermal64) gfs_t64_eos(simpar);
    if(tx.on){
        VORORK4_TBPP(simpar)=NULL;VORO_BASICCELL(simpar)=NULL;
        if(!gfs_rk4_tx_final(simpar,&tx,Dtime)) goto gfs_rk4_trial_rejected;
    }
#endif
#ifdef USE_CUDA
    if(tx.on && !gfs_rk4_tx_valid(simpar,&tx,0)) goto gfs_rk4_trial_rejected;
#endif
#ifdef USE_CUDA
    if(wall.on && !gfs_wall_valid(simpar,&wall,0)) goto gfs_wall_trial_rejected;
#endif
	gfs_rk4_stage_diagnostic_profiled(simpar,"final_geometry",Dtime,0,&_t_stage_diag);

	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

#ifdef USE_CUDA
    if(wall.on && !gfs_wall_decide(simpar,&wall,Dtime)) goto gfs_wall_trial_rejected;
#endif

	/* Update w2 */
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
			if(GAS_Kappa(simpar) <0){
				sbp[i].w2 = -GAS_Kappa(simpar);
			}
			else if (GAS_Kappa(simpar) >0 && !w2lin){
				sbp[i].w2hydro = getw2forHydroParticle(simpar,(treevorork4particletype*)(sbp+i),Dtime);
				applyW2Controls(simpar, (treevorork4particletype*)(sbp+i), Dtime);
			}
		}
	}

	/* Energy bookkeeping for the disk (SEDOV_PHASE1=1 or EUNHA_IC=kepler).
	 * ie <= 0 here is what the refresh below floors to P = 1e-6. */
	double rk4e_floor_l = 0; int rk4e_neg_l = 0;
	int rk4e_on = sedov_phase1_on()
		|| (getenv("EUNHA_IC") && strcmp(getenv("EUNHA_IC"), "kepler") == 0);

	/* GFS_ENTROPY_SWITCH / GFS_HALF_LIMIT, once per step on the final
	 * state (see gfs_es_config). ie_E is the energy-equation value,
	 * including any CPU stage floor. The ledger books ie - ie_E:
	 * es_de from the switch and hl_de from the half-limit. */
	double es_de_l = 0, hl_de_l = 0; int es_n_l = 0, hl_n_l = 0;
	if(gfs_es_step){
		postype gax = GAS_ACCX(simpar), gay = GAS_ACCY(simpar);
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
			double V = (double)sbp[i].volume, V0 = (double)GFS_ES_V0(sbp[i]);
			double ie0 = (double)GFS_ES_IE0(sbp[i]);
			double ieE = (double)sbp[i].ie, ie1 = ieE;
			if(!(V > 0) || !(V0 > 0) || !(ie0 > 0)) continue;
			if(gfs_es_on){
				postype gx = gax, gy = gay;
				kepler_accel(sbp[i].x, sbp[i].y, &gx, &gy);
				double eg = (double)sbp[i].mass * sqrt((double)(gx*gx + gy*gy)) * sqrt(V);
				double eth = (0.5*ie0 > ieE) ? 0.5*ie0 : ieE;
				if(gfs_es_coef*eg > eth){
					ie1 = ie0 * pow(V0/V, (double)(Gamma-1));
					es_de_l += ie1 - ieE;
					es_n_l++;
				}
			}
			if(gfs_half_on && ie1 < 0.5*ie0){
				hl_de_l += 0.5*ie0 - ie1;
				hl_n_l++;
				ie1 = 0.5*ie0;
			}
			sbp[i].ie = (postype)ie1;
		}
	}

	/* GFS_DUAL_ENERGY: ie < eta*ie_K takes ie_K before the floor below.
	 * GFS_FLOOR_LOG=1 prints up to 8 such cells per rank per step (before
	 * the change), with R from the Kepler centre. Both off by default. */
	double de_inj_l = 0; int de_n_l = 0;
	{
		double de_eta = gfs_dual_energy_eta();
		static int flog = -1;
		if(flog < 0){
			const char *fl = getenv("GFS_FLOOR_LOG");
			flog = (fl && fl[0] == '1') ? 1 : 0;
		}
		if((de_eta > 0 || flog) && GAS_ENTROPY_MODE(simpar) != 1){
			postype kcx, kcy;
			int nlog = 0;
			kepler_center(&kcx, &kcy);
			for(i=0;i<VORO_NP(simpar);i++){
				if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
				if(!(sbp[i].volume > 0)) continue;
				double den_i = (double)sbp[i].mass/(double)sbp[i].volume;
				double ieK = (sbp[i].stress.K > 0)
					? (double)sbp[i].stress.K * pow(den_i, (double)Gamma)
					  * (double)sbp[i].volume / (double)(Gamma-1)
					: 0.0;
				int reset = (de_eta > 0 && ieK > 0 && (double)sbp[i].ie < de_eta*ieK);
				if(flog && (reset || sbp[i].ie <= 0) && nlog < 8){
					double dx = (double)(sbp[i].x - kcx), dy = (double)(sbp[i].y - kcy);
					fprintf(stderr, "[RK4F] r%d x=%.5f y=%.5f R=%.4f den=%.4e ie=%.4e ie_K=%.4e ie/ie_K=%.3e vol=%.4e reset=%d\n",
							MYID(simpar), (double)sbp[i].x, (double)sbp[i].y, sqrt(dx*dx+dy*dy),
							den_i, (double)sbp[i].ie, ieK,
							(ieK > 0 ? (double)sbp[i].ie/ieK : 0.0), (double)sbp[i].volume, reset);
					nlog++;
				}
				if(reset){
					de_inj_l += ieK - (double)sbp[i].ie;
					de_n_l++;
					sbp[i].ie = (postype)ieK;
				}
			}
		}
	}

	if(rk4e_on && GAS_ENTROPY_MODE(simpar) != 1){
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
			if(sbp[i].ie <= 0){
				rk4e_neg_l++;
				rk4e_floor_l += 1e-6*(double)sbp[i].volume/(double)(Gamma-1) - (double)sbp[i].ie;
			}
		}
	}

	/* Update pressure, csound, NaN check. Thermal64 EOS mirrors were already
	 * derived from authoritative double U/V immediately after final geometry. */
	{
		int entropy_mode = GAS_ENTROPY_MODE(simpar);
		postype K_floor = GAS_K_FLOOR(simpar);
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for(i=0;i<VORO_NP(simpar);i++){
			if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
				if(!thermal64){
					sbp[i].den = sbp[i].mass/sbp[i].volume;
					if(entropy_mode == 1){
						if(sbp[i].stress.K < K_floor) sbp[i].stress.K = K_floor;
						sbp[i].pressure = sbp[i].stress.K * pow((double)sbp[i].den, (double)Gamma);
						sbp[i].ie = sbp[i].pressure * sbp[i].volume / (Gamma-1);
					} else {
						sbp[i].pressure = sbp[i].ie/sbp[i].volume * (Gamma-1);
						if(sbp[i].pressure <= 0){
							sbp[i].pressure = 1e-6;
							sbp[i].ie = sbp[i].pressure * sbp[i].volume / (Gamma-1);
						}
					}
					sbp[i].csound = sqrt(Gamma*sbp[i].pressure/sbp[i].den);
				}
			}
			else {
				sbp[i].vx = sbp[i].vy = 0;
				sbp[i].w2 = sbp[i].rk4.w2backup;
			}
		}
	}
	if(rk4e_on){
		double eh_l = 0, ep_l = 0, eh_g, ep_g, fl_g;
		double ei_l = 0, ei_g = 0, dei_g = 0;
		int ng_g, dn_g = 0;
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
			double m = (double)sbp[i].mass;
			eh_l += gfs_t64_U(sbp+i) + 0.5*m*((double)sbp[i].vx*(double)sbp[i].vx
					+ (double)sbp[i].vy*(double)sbp[i].vy);
			ei_l += gfs_t64_U(sbp+i);
			ep_l += m*(double)kepler_phi(sbp[i].x, sbp[i].y);
		}
		MPI_Allreduce(&eh_l, &eh_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&ep_l, &ep_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&ei_l, &ei_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&de_inj_l, &dei_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&de_n_l, &dn_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&rk4e_floor_l, &fl_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&rk4e_neg_l, &ng_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
		double sfl_g = 0; int sfl_n_g = 0;
		MPI_Allreduce(&gfs_stage_floor_l, &sfl_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&gfs_stage_floor_n_l, &sfl_n_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
		gfs_stage_floor_l = 0; gfs_stage_floor_n_l = 0;
		double es_de_g = 0, hl_de_g = 0; int es_n_g = 0, hl_n_g = 0;
		if(gfs_es_step){
			MPI_Allreduce(&es_de_l, &es_de_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
			MPI_Allreduce(&hl_de_l, &hl_de_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
			MPI_Allreduce(&es_n_l, &es_n_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
			MPI_Allreduce(&hl_n_l, &hl_n_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
		}
		long long npair_l = gfs_pair_face_ends, npair_g = 0;
		MPI_Allreduce(&npair_l, &npair_g, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM(simpar));
		/* [RK4E] energies above are global; audit stage sums must have the
		 * same scope before they are compared. Keep the reduction diagnostic
		 * only so ordinary runs incur no additional MPI collective. */
		double eaud_g[5] = {0, 0, 0, 0, 0};
		if(gfs_eaud_on()){
			double eaud_l[5] = {gfs_eaud_hyd, gfs_eaud_hyd_abs,
				gfs_eaud_wg, gfs_eaud_eh0, gfs_eaud_ep0};
			MPI_Allreduce(eaud_l, eaud_g, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		}
		if(MYID(simpar)==0){
			static double Et0 = 0, Eh0 = 0, fl_cum = 0, de_cum = 0;
			static double es_cum = 0, hl_cum = 0, sfl_cum = 0;
			static int st = 0, first = 1;
			st++;
			fl_cum += fl_g;
			de_cum += dei_g;
			double et = eh_g + ep_g;
			if(first){ Et0 = et; Eh0 = eh_g; first = 0; }
			fprintf(stderr,
				"[RK4E] step=%d dt=%.3e E_hyd=%.6e E_pot=%.6e E_tot=%.6e dEtot/|Etot0|=%.3e dEhyd/Ehyd0=%.3e n_ie_le0=%d floor_inj=%.3e floor_cum=%.3e n_pair=%lld E_int=%.6e n_de=%d de_inj=%.3e de_cum=%.3e",
				st, (double)Dtime, eh_g, ep_g, et,
				(Et0 != 0 ? (et-Et0)/fabs(Et0) : 0), (Eh0 != 0 ? (eh_g-Eh0)/Eh0 : 0),
				ng_g, fl_g, fl_cum, npair_g, ei_g, dn_g, dei_g, de_cum);
			/* Extra columns at the end of [RK4E], only when the switch or
			 * the half-limit is on. The ledger becomes
			 * dEtot*|Etot0| ~ floor_cum + de_cum + es_cum + hl_cum. */
			if(gfs_es_step){
				es_cum += es_de_g;
				hl_cum += hl_de_g;
				fprintf(stderr,
					" n_es=%d es_de=%.3e es_cum=%.3e n_half=%d hl_de=%.3e hl_cum=%.3e",
					es_n_g, es_de_g, es_cum, hl_n_g, hl_de_g, hl_cum);
			}
			/* CPU stage floor. The GPU path floors only P in the stages, so
			 * a negative ie reaches the end-of-step floor and is counted in
			 * floor_cum there. Ledger:
			 * dEtot*|Etot0| ~ floor_cum + sfl_cum + de_cum (+ es_cum, hl_cum). */
			sfl_cum += sfl_g;
			fprintf(stderr, " n_sfl=%d sfl_inj=%.3e sfl_cum=%.3e", sfl_n_g, sfl_g, sfl_cum);
			if(gfs_eaud_on()){
				static double rkh_cum = 0, rkp_cum = 0, hyd_cum = 0;
				double dEh = eh_g - eaud_g[3], dEp = ep_g - eaud_g[4];
				double rkh = dEh - eaud_g[0] - eaud_g[2] - fl_g - sfl_g;
				double rkp = dEp + eaud_g[2];
				rkh_cum += rkh; rkp_cum += rkp; hyd_cum += eaud_g[0];
				fprintf(stderr, " aud_hyd=%.3e aud_habs=%.3e aud_rkh=%.3e aud_rkp=%.3e hyd_cum=%.3e rkh_cum=%.3e rkp_cum=%.3e",
					eaud_g[0], eaud_g[1], rkh, rkp, hyd_cum, rkh_cum, rkp_cum);
			}
			fprintf(stderr, "\n");
			fflush(stderr);
		}
	}

	/* CD10 alpha update after full RK4 step */
	if(av_mode >= 1){
		update_alpha_cd_2d(simpar, Dtime);
	}

	gfs_w2lin_active = 0;
	gfs_dynw2_active = 0;
	_t_fin = MPI_Wtime() - _t_last_end;
	_t_last_end = MPI_Wtime();
	{
		static int _step_timer = 0;
		_step_timer++;
		double _t_total = _t_update + _t_force + _t_post + _t_fin;
		const char *_profile_env = getenv("GFS_RK4_GAP_PROFILE");
		if (_profile_env && atoi(_profile_env)>0 && MYID(simpar)==0) {
			double wall=_t_last_end-_rk4_profile_begin;
			double gaps=_t_gap_prelude+_t_gap_after_update+_t_gap_after_force+_t_gap_after_post;
			printf("[RK4 gap] step=%d wall=%.6fs tracked=%.6fs prelude=%.6fs after_update=%.6fs after_force=%.6fs after_post=%.6fs gaps=%.6fs stage_diag=%.6fs closure=%.3e\n",
				_step_timer,wall,_t_total,_t_gap_prelude,_t_gap_after_update,
				_t_gap_after_force,_t_gap_after_post,gaps,_t_stage_diag,wall-_t_total-gaps);
		}
		if(MYID(simpar) == 0)
			printf("[CPU step %d] update=%.1fs force=%.1fs post=%.1fs final=%.1fs | total=%.1fs\n",
				_step_timer, _t_update, _t_force, _t_post, _t_fin, _t_total);
		fflush(stdout);
	}

#ifdef USE_CUDA
    {
        treevorostressrk4particletype *q=(void*)VORORK4_TBP(simpar);
        for(ptrdiff_t k=0;k<VORO_NP(simpar);k++){
            double rho=q[k].mass/q[k].weight_thermal.V;
            double P=(Gamma-1.)*q[k].weight_thermal.U/q[k].weight_thermal.V;
            q[k].ie=(float)q[k].weight_thermal.U;q[k].volume=(float)q[k].weight_thermal.V;
            q[k].den=(float)rho;q[k].pressure=(float)P;q[k].csound=(float)sqrt(Gamma*P/rho);
        }
    }
    gfs_rk4_tx_commit(&tx);
    gfs_wall_commit(simpar,&wall,Dtime);
    if(weight_rk4){
        gfs_native_u64_roundoff.steps++;
        gfs_native_u64_roundoff.signed_sum+=(long double)weight_store_signed;
        gfs_native_u64_roundoff.absolute_sum+=(long double)weight_store_abs;
        gfs_native_u64_roundoff.last_time=gfs_rk4_context_time+Dtime;
    }
    if(weight_rk4 && (gfs_native_u64_roundoff.steps==1 || gfs_native_u64_roundoff.steps%(unsigned)u64_audit_every==0)){
        treevorostressrk4particletype *weighted=(void*)VORORK4_TBP(simpar);
        long double U=0,T=0,Phi=0,Tw=0,pi_sum=0,muW=0;
        double maxW=0,maxpi=0;
        for(ptrdiff_t k=0;k<VORO_NP(simpar);k++){
            const treevorostressrk4particletype *a=weighted+k;
            U+=a->weight_thermal.U;T+=.5*a->mass*(a->vx*a->vx+a->vy*a->vy);
            Phi+=a->mass*kepler_phi(a->x,a->y);Tw+=gfs_weight_energy(&a->weight);
            pi_sum+=a->weight.pi;muW+=(long double)a->weight.inertia*a->weight.W;
            maxW=fmax(maxW,fabs(a->weight.W));maxpi=fmax(maxpi,fabs(a->weight.pi));
        }
        fprintf(stderr,"[WEIGHT_ACCEPT_AUDIT] step=%d t=%.17g h=%.17g U=%.17Lg T=%.17Lg Phi=%.17Lg Tw=%.17Lg Eaug=%.17Lg pi_sum=%.17Lg muW=%.17Lg maxW=%.17g maxpi=%.17g thermal_store_signed=%.17g thermal_store_abs=%.17g\n",
            gfs_rk4_context_step,gfs_rk4_context_time+Dtime,Dtime,U,T,Phi,Tw,U+T+Phi+Tw,pi_sum,muW,maxW,maxpi,weight_store_signed,weight_store_abs);
    }
#endif
    return Dtime;
#ifdef USE_CUDA
gfs_wall_trial_rejected:
    gfs_wall_reject(simpar,&wall,Dtime);
    sbp=(treevorostressrk4particletype*)VORORK4_TBP(simpar);
    Dtime=0;
    goto gfs_rk4_trial_restart;
gfs_rk4_trial_rejected:
    if(gfs_rk4_tx_reject(simpar,&tx,Dtime>0?Dtime:tx.ceiling)){
        sbp=(treevorostressrk4particletype*)VORORK4_TBP(simpar);
        Dtime=0;
        goto gfs_rk4_trial_restart;
    }
    return 0;
#endif
}

#include "gfs_kdk_lts.h"
#include "gfs_kdk_lts_block2.inc"

/* ================================================================
 *  exam2d_vph_kdk_int_blend (EVOLMETHOD=3):
 *    KDK leapfrog integrator for the *blend* (Voronoi) hydro path.
 *    2 force evals per step vs RK4's 4 → ~2x faster, 2nd-order time
 *    accuracy (matches 2nd-order spatial reconstruction).
 *
 *    CFL: Athena++-style FIXED Δx_uniform = Lx/Nx.
 *      Dtime = Courant * Δx_uniform / max_global(stress.vsig_max)
 *
 *    Flow (mirrors exam2d_vph_rk4_int_lagmfm but calls blend routines):
 *      1) update density/pressure + force eval at (x_n, v_n)
 *         → (a_n, du_n) ; compute Dtime from fixed-Δx CFL
 *      2) half-kick: v += 0.5·Dtime·a_n;  ie += 0.5·Dtime·du_n
 *      3) drift:     x += Dtime·v
 *      4) postStage + migrate handled below
 *      5) update density/pressure + force at (x_{n+1}, v_{n+1/2})
 *         → (a_{n+1}, du_{n+1})
 *      6) half-kick: v += 0.5·Dtime·a_{n+1}; ie += 0.5·Dtime·du_{n+1}
 *
 *    Same Dtime is used throughout the step (consistent leapfrog).
 * ================================================================ */
static int gfs_native_u64_w0_kdk_mode(void){
	const char *e=getenv("GFS_NATIVE_U64_W0_KDK");
	const char *w=getenv("GFS_NATIVE_U64_W0_EVOLVE");
	return e && !strcmp(e,"1") && w && !strcmp(w,"1");
}

#ifdef USE_CUDA
#include "gfs_unified_kdk.inc"
#include "gfs_native_weight_kdk.inc"
#include "gfs_material_ssprk2_native.inc"
#include "gfs_material_mpi.inc"
/* Geometry refresh after accepted ownership changes, with the same stage
 * samples and high/low image coordinates as the native material RHS. */
int gfs_material_cylinder_refresh(SimParameters*s,double t){
 if(NID(s)>1){void*ticket=NULL;SimParameters*view=gfs_material_mpi_view_begin(s,&ticket);
  int ok=gfs_material_cylinder_refresh(view,t);MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,MPI_COMM(s));
  gfs_material_mpi_view_end(ticket,0);return ok;
 }
#ifdef GFS_VARIATIONAL_PRESSURE
 if(gfs_native_hydro_mode(s)==GFS_HYDRO_DYNAMIC_VARIATIONAL)return gfs_vp_cylinder_refresh(s,t);
#endif
 double xmin,ymin,xmax,ymax;const char*e=getenv("GFS_MATERIAL_DT");double cap=e?strtod(e,NULL):0;
 if(!gfs_material_cylinder_mode()||!(cap>0)||!gfs_material_cylinder_search(s,t+cap,&xmin,&ymin,&xmax,&ymax)||
    !gfs_material_evaluation_set(t,cap,1))return 0;
 gpu_geometry_trial_begin();
 updateDenW2Pressure2DBlend(s,xmin,ymin,xmax,ymax,GAS_GAMMA(s),gfs_material_cylinder_padding,
   searchCellRk4Neighbors2D,findCellRk4BP2D,mkLinkedList2D_oExam,1);
 int ok=!gpu_geometry_trial_failed();gpu_geometry_trial_end();gfs_material_evaluation_clear();
 if(VORORK4_TBPP(s)){my_free(VORORK4_TBPP(s));VORORK4_TBPP(s)=NULL;VORO_NPAD(s)=0;}
 gpu_get_context()->tess_faces_on_device=0;
 return ok;
}

#endif

double exam2d_vph_kdk_int_blend(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype)),
		void (*postStage)(SimParameters *)
		){
#ifdef USE_CUDA
    (void)gfs_native_hydro_mode(simpar);
    const char *material_env=getenv("GFS_MATERIAL_EVOLVE");
    if(material_env&&!strcmp(material_env,"1"))
        return gfs_material_ssprk2_mpi(simpar,paddingAllTreeParticles,find2DNeighborBP,
                                     find2DCellBP,mkLinkedList2D,postStage);
    if(gfs_native_periodic_weight_kdk_mode())
        return gfs_native_weight_kdk(simpar,paddingAllTreeParticles,find2DNeighborBP,
                                     find2DCellBP,mkLinkedList2D,postStage);
    const char *unified_env=getenv("GFS_UNIFIED_HYDRO");
    if(unified_env&&!strcmp(unified_env,"1"))
        return gfs_unified_kdk(simpar,paddingAllTreeParticles,find2DNeighborBP,
                              find2DCellBP,mkLinkedList2D,postStage);
#endif

	const int native_u64_kdk=gfs_native_u64_w0_kdk_mode();
	const int kdk_adiabatic_volume=gfs_kdk_adiabatic_volume_on();
	const int kdk_fixedpoly_wall_events=gfs_kdk_fixedpoly_wall_events();
	const char *lts_block2_env=getenv("GFS_KDK_LTS_BLOCK2");
	const int native_u64_kdk_lts_block2=native_u64_kdk &&
		lts_block2_env && !strcmp(lts_block2_env,"1");
	if(lts_block2_env && !strcmp(lts_block2_env,"1") && !native_u64_kdk){
		fprintf(stderr,"[KDK_LTS_BLOCK2] requires the native U64 W0 KDK path\n");
		MPI_Abort(MPI_COMM(simpar),96);
	}
	static double native_u64_kdk_etot0=0;
	static int native_u64_kdk_e0_ready=0;
	int i;
	treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	if(native_u64_kdk){
		int ranks=0;
		MPI_Comm_size(MPI_COMM(simpar),&ranks);
		const char *poly=getenv("GFS_KEPLER_FIXED_POLYGON");
		const char *no_wall=getenv("GFS_KEPLER_KDK_NO_WALL_EVENTS");
		const char *kdk_wall=getenv("GFS_KEPLER_KDK_FIXEDPOLY_WALL_EVENTS");
		const char *legacy_wall=getenv("GFS_KEPLER_WALL_EVENTS");
		const char *circle=getenv("GFS_KEPLER_CIRCLE_EVENTS");
		const char *raw=getenv("GFS_GPU_RAW_FACES");
		const char *finalv=getenv("GFS_GPU_FINAL_VOLUME");
		const int no_wall_on=no_wall && !strcmp(no_wall,"1");
		const int kdk_wall_on=kdk_wall && !strcmp(kdk_wall,"1");
		const int no_wall_valid=!no_wall || !strcmp(no_wall,"0") || no_wall_on;
		const int kdk_wall_valid=!kdk_wall || !strcmp(kdk_wall,"0") || kdk_wall_on;
		if(ranks!=1 || GAS_EVOLMETHOD(simpar)!=3 ||
		   !poly || strcmp(poly,"1") || !no_wall_valid || !kdk_wall_valid ||
		   (no_wall_on==kdk_wall_on) || (legacy_wall && strcmp(legacy_wall,"0")) ||
		   (circle && strcmp(circle,"0")) || postStage!=fixed_polygon_postStage_blend ||
		   GAS_Kappa(simpar)!=0 || GAS_AVMODE(simpar)!=5 ||
		   GAS_ENTROPY_MODE(simpar)!=0 || GAS_VISCOSITY(simpar)!=0 ||
		   GAS_AlphaVis(simpar)!=0 || GAS_BetaVis(simpar)!=0 ||
		   GAS_FCENTROID(simpar)!=0 || GAS_XSPHEPS(simpar)!=0 ||
		   !GAS_GPU_ENABLED(simpar) || gfs_weight_native_active() ||
		   (kdk_adiabatic_volume && (GAS_ENTROPY_MODE(simpar)!=0 ||
		      GAS_VISCOSITY(simpar)!=0 || GAS_Kappa(simpar)!=0 ||
		      GAS_FCENTROID(simpar)!=0)) ||
		   !raw || strcmp(raw,"1") || !finalv || strcmp(finalv,"1")){
			fprintf(stderr,"[U64_KDK_GUARD] requires one-rank frozen-W0 native thermal state, CUDA raw/final geometry, fixed polygon, exactly one KDK wall mode, and inviscid av5\n");
			MPI_Abort(MPI_COMM(simpar),99);
		}
		if(kdk_wall_on) gfs_kdk_fixedpoly_wall_init();
		if(kdk_adiabatic_volume && MYID(simpar)==0){
			static int adiabatic_banner=0;
			if(!adiabatic_banner){
				fprintf(stderr,"[KDK_ADIABATIC_VOLUME] enabled; exact fixed-mass PdV map U*V^(Gamma-1)=constant between force evaluations\n");
				adiabatic_banner=1;
			}
		}
		if(MYID(simpar)==0){
			fprintf(stderr,"[U64_KDK_GUARD] enabled; U64 half-kicks, strict positivity, no legacy clipping, fixedpoly_wall=%d\n",kdk_wall_on);
			fflush(stderr);
		}
	}
	if(native_u64_kdk && !native_u64_kdk_e0_ready){
		double e0_l=0,e0_g=0;
		int bad0_l=0,bad0_g=0;
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i),SIMBOX(simpar).x.max,SIMBOX(simpar).y.max))continue;
			double U=sbp[i].weight_thermal.U,V=sbp[i].weight_thermal.V;
			double m=(double)sbp[i].mass;
			if(!(U>0) || !(V>0) || !isfinite(U) || !isfinite(V)){bad0_l++;continue;}
			e0_l+=U+0.5*m*((double)sbp[i].vx*sbp[i].vx+(double)sbp[i].vy*sbp[i].vy)
				+m*(double)kepler_phi(sbp[i].x,sbp[i].y);
		}
		MPI_Allreduce(&e0_l,&e0_g,1,MPI_DOUBLE,MPI_SUM,MPI_COMM(simpar));
		MPI_Allreduce(&bad0_l,&bad0_g,1,MPI_INT,MPI_SUM,MPI_COMM(simpar));
		if(bad0_g || !isfinite(e0_g) || e0_g==0){
			fprintf(stderr,"[U64_KDK_GUARD] invalid U64 restart energy state before first step\n");
			MPI_Abort(MPI_COMM(simpar),99);
		}
		native_u64_kdk_etot0=e0_g;
		native_u64_kdk_e0_ready=1;
		if(MYID(simpar)==0)
			fprintf(stderr,"[U64_KDK_INIT] restart Etot0=%.15e; initial state is the comparison reference\n",native_u64_kdk_etot0);
	}
	postype xmin,ymin,xmax,ymax,OrderOfAccuracy;
	postype Courant = GAS_COURANT(simpar);
	postype Gamma = GAS_GAMMA(simpar);
	int av_mode = GAS_AVMODE(simpar);
	postype xsph_eps = GAS_XSPHEPS(simpar);

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	xmin = Xmin_HydroExam(simpar)-cellsize;
	ymin = Ymin_HydroExam(simpar)-cellsize;
	xmax = Xmax_HydroExam(simpar)+cellsize;
	ymax = Ymax_HydroExam(simpar)+cellsize;

	OrderOfAccuracy = VoroAccuracyOrder(simpar);

	postype Dtime, dt_dummy;
	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;
	/* Athena++-style fixed Δx_uniform = Lx/Nx (initial grid spacing) */
	postype dx_uniform = Lx / NX(simpar);
	postype accx_ext = GAS_ACCX(simpar), accy_ext = GAS_ACCY(simpar);

	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] H entry np=%td sbp=%p\n", VORO_NP(simpar), (void*)sbp); fflush(stderr); }
	for(i=0;i<VORO_NP(simpar);i++) {
		sbp[i].w2old = sbp[i].w2;
		sbp[i].rk4.w2backup = sbp[i].w2;
	}
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] I after w2backup loop\n"); fflush(stderr); }

	if(av_mode >= 1)
		for(i=0;i<VORO_NP(simpar);i++)
			sbp[i].stress.vsig_max = 0;
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] J after vsig_max reset\n"); fflush(stderr); }

	/* CD10 first-call defensive init (mirror of RK4 path) */
	{
		static int first_call = 1;
		if(first_call && av_mode >= 1){
			postype cd_amin_init = GAS_CDAMIN(simpar);
			for(i=0;i<VORO_NP(simpar);i++){
				sbp[i].stress.divv_old = 0;
				sbp[i].stress.alpha_cd = cd_amin_init;
			}
			first_call = 0;
		}
	}
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] K before updateDen\n"); fflush(stderr); }

	double _t0, _t_update=0, _t_force=0, _t_post=0, _t_fin=0;
	int lts_block2_used=0;
	int kdk_u64_bad=0;
	double *kdk_volume_start=NULL;

	/* === Stage 1: force eval at (x_n, v_n) === */
	_t0 = MPI_Wtime();
	updateDenW2Pressure2DBlend(simpar, xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles, find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, 1);
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] L after stage1 updateDen\n"); fflush(stderr); }
	_t_update += MPI_Wtime() - _t0;
	_t0 = MPI_Wtime();
#ifdef USE_CUDA
	if (GAS_GPU_ENABLED(simpar))
		dt_dummy = getAccVoro2DBlend_GPU(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#endif
	dt_dummy = getAccVoro2DBlend(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	(void)dt_dummy;
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] M after stage1 force\n"); fflush(stderr); }
	_t_force += MPI_Wtime() - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* Athena++-style CFL: Dtime = Courant * Δx_uniform / max_global(vsig_max) */
	{
		postype vsig_max_local = 1e-30;
		for(i=0;i<VORO_NP(simpar);i++){
			postype v = (av_mode >= 1) ? sbp[i].stress.vsig_max : 0;
			/* Fallback for av_mode==0: vsig ~ 2*csound */
			if(v <= 0) v = 2.0 * sbp[i].csound;
			if(v > vsig_max_local) vsig_max_local = v;
		}
		postype vsig_max_global;
		MPI_Allreduce(&vsig_max_local, &vsig_max_global, 1, MPI_POSTYPE, MPI_MAX, MPI_COMM(simpar));
		Dtime = Courant * dx_uniform / vsig_max_global;
		/* Face dt uses the true generator separation. The uniform-dx
		 * step above stays larger than a gap that has already narrowed,
		 * so a converging pair crosses in one drift. */
		if(dt_dummy > (postype)0 && dt_dummy < Dtime) Dtime = dt_dummy;
		{
			postype dtk = kepler_dt_limit(simpar, VORORK4_TBP(simpar),
					TVORORK4_DDINFO(simpar)[0].n_size, VORO_NP(simpar));
			if(dtk < Dtime) Dtime = dtk;
		}
		if(native_u64_kdk && gfs_rk4_step_ceiling > 0 &&
		   Dtime > (postype)gfs_rk4_step_ceiling)
			Dtime = (postype)gfs_rk4_step_ceiling;
		if(native_u64_kdk && (!(Dtime > 0) || !isfinite((double)Dtime))){
			fprintf(stderr,"[U64_KDK_GUARD] invalid/nonpositive timestep %.17g\n",(double)Dtime);
			MPI_Abort(MPI_COMM(simpar),99);
		}
	}

	
	/* Diagnostic-only local-step planning. This reports bins from the local
	 * GPU dt candidates but deliberately leaves the global KDK trajectory
	 * unchanged. The report excludes neighbor limiting, flux-register cost,
	 * and the active-cell Voronoi geometry savings that the full LTS path must
	 * implement. */
	{
		static int plan_reported = 0;
		const char *plan_env = getenv("GFS_KDK_LTS_PLAN_DIAG");
		if(native_u64_kdk && plan_env && !strcmp(plan_env,"1") && !plan_reported){
			unsigned long long nbin_local[GFS_KDK_LTS_MAX_BIN + 1] = {0};
			unsigned long long nbin_global[GFS_KDK_LTS_MAX_BIN + 1] = {0};
			unsigned long long nlocal = 0, nglobal = 0;
			double work_local = 0.0, work_global = 0.0;
			int bad_local = 0, bad_global = 0;
			for(i=0;i<VORO_NP(simpar);i++){
				if(!targetBP((treevorork4particletype*)(sbp+i),Lx,Ly)) continue;
				double candidate = (double)sbp[i].dt;
				if(!isfinite(candidate) || candidate <= 0.0){
					bad_local++;
					continue;
				}
				if(candidate < (double)Dtime) candidate = (double)Dtime;
				int b = gfs_kdk_lts_bin_from_dt(candidate,(double)Dtime,
					GFS_KDK_LTS_MAX_BIN);
				if(b < 0){ bad_local++; continue; }
				nbin_local[b]++;
				nlocal++;
				work_local += ldexp(1.0,-b);
			}
			MPI_Allreduce(nbin_local,nbin_global,GFS_KDK_LTS_MAX_BIN+1,
				MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_COMM(simpar));
			MPI_Allreduce(&nlocal,&nglobal,1,MPI_UNSIGNED_LONG_LONG,
				MPI_SUM,MPI_COMM(simpar));
			MPI_Allreduce(&work_local,&work_global,1,MPI_DOUBLE,
				MPI_SUM,MPI_COMM(simpar));
			MPI_Allreduce(&bad_local,&bad_global,1,MPI_INT,
				MPI_SUM,MPI_COMM(simpar));
			if(bad_global || nglobal==0){
				fprintf(stderr,"[KDK_LTS_PLAN] invalid local timestep candidates=%d cells=%llu\n",
					bad_global,nglobal);
				MPI_Abort(MPI_COMM(simpar),98);
			}
			if(MYID(simpar)==0){
				double active_fraction=work_global/(double)nglobal;
				fprintf(stderr,"[KDK_LTS_PLAN] dt_base=%.9e cells=%llu active_fraction=%.6e ideal_cell_update_ratio=%.3f neighbor_limit=not_applied geometry_work=unchanged bins=",
					(double)Dtime,nglobal,active_fraction,
					(active_fraction>0.0)?1.0/active_fraction:0.0);
				for(int b=0;b<=GFS_KDK_LTS_MAX_BIN;b++)
					if(nbin_global[b])
						fprintf(stderr,"%s%d:%llu",b?",":"",b,nbin_global[b]);
				fprintf(stderr,"\n");
				fflush(stderr);
			}
			plan_reported=1;
		}
	}
	if(native_u64_kdk_lts_block2){
		int lts_rc=gfs_kdk_lts_block2(simpar,sbp,Dtime,
			(postype)gfs_rk4_step_ceiling,
			xmin,ymin,xmax,ymax,OrderOfAccuracy,Courant,Gamma,
			paddingAllTreeParticles,find2DNeighborBP,find2DCellBP,
			mkLinkedList2D,postStage,targetBP,Lx,Ly,&Dtime,
			&_t_update,&_t_force,&_t_post);
		if(lts_rc<0){
			fprintf(stderr,"[KDK_LTS_BLOCK2] candidate failed its entry contract\n");
			MPI_Abort(MPI_COMM(simpar),96);
		}
		lts_block2_used=(lts_rc>0);
	}
	if(!lts_block2_used){
	if(kdk_adiabatic_volume){
		const int nv=(int)VORO_NP(simpar);
		kdk_volume_start=(double*)malloc((size_t)nv*sizeof(double));
		if(!kdk_volume_start){fprintf(stderr,"[KDK_ADIABATIC_VOLUME] volume snapshot allocation failed\n");MPI_Abort(MPI_COMM(simpar),99);}
		for(i=0;i<nv;i++)kdk_volume_start[i]=sbp[i].weight_thermal.V;
	}
	/* dK rate-limiter: clamp |dK|*dt_ref/K <= rate_max before stage-1 half-kick */
	clamp_dK_rate_limiter(simpar, Dtime);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* Half-kick with a_n, du_n */
	postype half_dt = 0.5 * Dtime;
	/* kepler_accel lazily reads process-constant environment values without
	 * atomics; initialize it serially before the independent cell loop. */
	if(native_u64_kdk){
		postype warm_ax=0,warm_ay=0;
		kepler_accel((postype)0,(postype)0,&warm_ax,&warm_ay);
	}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:kdk_u64_bad)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
			postype axk = accx_ext, ayk = accy_ext;
			kepler_accel(sbp[i].x, sbp[i].y, &axk, &ayk);
			if(native_u64_kdk){
				double U0=sbp[i].weight_thermal.U;
				double Udot=sbp[i].weight_thermal.Udot;
				double U1=kdk_adiabatic_volume ? U0 : U0+Udot*(double)half_dt;
				if(!(U0>0) || !isfinite(U0) || !isfinite(Udot) ||
				   (!kdk_adiabatic_volume && (!(U1>0) ||
				    !isfinite(U1) || !isfinite((float)U1)))){
					kdk_u64_bad=1;
					continue;
				}
				sbp[i].vx += (sbp[i].ax + axk) * half_dt;
				sbp[i].vy += (sbp[i].ay + ayk) * half_dt;
				sbp[i].weight_thermal.U=U1;
				sbp[i].ie=(float)U1;
				sbp[i].stress.K += sbp[i].stress.dK * half_dt;
			} else if(sedov_phase1_on()){
				phase1_half_kick(sbp+i, half_dt, axk, ayk);
			} else {
				sbp[i].vx += (sbp[i].ax + axk) * half_dt;
				sbp[i].vy += (sbp[i].ay + ayk) * half_dt;
				sbp[i].ie += sbp[i].die             * half_dt;
				sbp[i].stress.K += sbp[i].stress.dK * half_dt;
			}
		}
	}
	if(native_u64_kdk && kdk_u64_bad){
		fprintf(stderr,"[U64_KDK_POSITIVITY] first half-kick produced invalid/nonpositive U; no clipping or floor applied\n");
		MPI_Abort(MPI_COMM(simpar),99);
	}

	/* Exact straight-segment reflection events inside the KDK drift. */
	unsigned long long kdk_wall_hits=0;
	double kdk_wall_jx=0.0,kdk_wall_jy=0.0;
	double kdk_wall_torque=0.0,kdk_wall_dk=0.0;
	int kdk_wall_bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:kdk_wall_hits,kdk_wall_jx,kdk_wall_jy,kdk_wall_torque,kdk_wall_dk) reduction(max:kdk_wall_bad)
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
			if(kdk_fixedpoly_wall_events){
				GfsKdkFixedPolyWallStats wall_stats;
				double x=(double)sbp[i].x,y=(double)sbp[i].y;
				double vx=(double)sbp[i].vx,vy=(double)sbp[i].vy;
				if(!gfs_kdk_fixedpoly_wall_drift(&x,&y,&vx,&vy,
					(double)Dtime,(double)sbp[i].mass,&wall_stats)){
					kdk_wall_bad=1;
					continue;
				}
				sbp[i].x=(postype)x; sbp[i].y=(postype)y;
				sbp[i].vx=(postype)vx; sbp[i].vy=(postype)vy;
				kdk_wall_hits+=wall_stats.impacts;
				kdk_wall_jx+=wall_stats.wall_jx;
				kdk_wall_jy+=wall_stats.wall_jy;
				kdk_wall_torque+=wall_stats.wall_torque;
				kdk_wall_dk+=wall_stats.kinetic_roundoff;
			} else {
				sbp[i].x += (sbp[i].vx + xsph_eps*sbp[i].stress.v_smooth_x) * Dtime;
				sbp[i].y += (sbp[i].vy + xsph_eps*sbp[i].stress.v_smooth_y) * Dtime;
			}
		}
	}
	if(kdk_wall_bad){
		fprintf(stderr,"[KDK_WALL_FAILURE] invalid, unresolved, or corner drift event at step=%d t=%.17g dt=%.17g\n",
			gfs_rk4_context_step,gfs_rk4_context_time,(double)Dtime);
		MPI_Abort(MPI_COMM(simpar),98);
	}
	if(kdk_wall_hits && MYID(simpar)==0){
		fprintf(stderr,"[KDK_WALL_LEDGER] step=%d t_start=%.17g t_end=%.17g hits=%llu wall_J=(%.17g,%.17g) wall_torque=%.17g kinetic_roundoff=%.17g\n",
			gfs_rk4_context_step,gfs_rk4_context_time,
			gfs_rk4_context_time+(double)Dtime,kdk_wall_hits,
			kdk_wall_jx,kdk_wall_jy,kdk_wall_torque,kdk_wall_dk);
		fflush(stderr);
	}

	_t0 = MPI_Wtime();
	postStage(simpar);
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] N after stage1 drift+postStage\n"); fflush(stderr); }
	_t_post += MPI_Wtime() - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) sbp[i].w2 = sbp[i].rk4.w2backup;
	if(av_mode >= 1)
		for(i=0;i<VORO_NP(simpar);i++) sbp[i].stress.vsig_max = 0;

	/* === Stage 2: force eval at drifted state, then second half-kick === */
	_t0 = MPI_Wtime();
	updateDenW2Pressure2DBlend(simpar, xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles, find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] O after stage2 updateDen\n"); fflush(stderr); }
	_t_update += MPI_Wtime() - _t0;
	sbp=(treevorostressrk4particletype*)VORORK4_TBP(simpar);
	if(kdk_adiabatic_volume){
		int adiabat_bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:adiabat_bad)
#endif
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i),Lx,Ly))continue;
			double Unew=0.0;
			if(!gfs_variational_adiabatic(sbp[i].weight_thermal.U,
					kdk_volume_start[i],sbp[i].weight_thermal.V,
					(double)Gamma,&Unew) || !isfinite((float)Unew) ||
					!((float)Unew>0.0f)){adiabat_bad=1;continue;}
			sbp[i].weight_thermal.U=Unew;
			sbp[i].ie=(float)Unew;
		}
		if(adiabat_bad){fprintf(stderr,"[KDK_ADIABATIC_VOLUME] invalid volume or thermal state after drift\n");MPI_Abort(MPI_COMM(simpar),99);}
	}
	_t0 = MPI_Wtime();
#ifdef USE_CUDA
	if (GAS_GPU_ENABLED(simpar))
		dt_dummy = getAccVoro2DBlend_GPU(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	else
#endif
	dt_dummy = getAccVoro2DBlend(simpar, xmin, ymin, xmax, ymax,
			OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
			find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	(void)dt_dummy;
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] P after stage2 force\n"); fflush(stderr); }
	_t_force += MPI_Wtime() - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* dK rate-limiter: clamp |dK|*dt_ref/K <= rate_max before stage-2 half-kick */
	clamp_dK_rate_limiter(simpar, Dtime);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* Second half-kick with a_{n+1}, du_{n+1} */
	{
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:kdk_u64_bad)
#endif
		for(i=0;i<VORO_NP(simpar);i++){
			if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
				postype axk = accx_ext, ayk = accy_ext;
				kepler_accel(sbp[i].x, sbp[i].y, &axk, &ayk);
				if(native_u64_kdk){
					double U0=sbp[i].weight_thermal.U;
					double Udot=sbp[i].weight_thermal.Udot;
					double U1=kdk_adiabatic_volume ? U0 : U0+Udot*(double)half_dt;
					if(!(U0>0) || !isfinite(U0) || !isfinite(Udot) ||
					   (!kdk_adiabatic_volume && (!(U1>0) ||
					    !isfinite(U1) || !isfinite((float)U1)))){
						kdk_u64_bad=1;
						continue;
					}
					sbp[i].vx += (sbp[i].ax + axk) * half_dt;
					sbp[i].vy += (sbp[i].ay + ayk) * half_dt;
					sbp[i].weight_thermal.U=U1;
					sbp[i].ie=(float)U1;
					sbp[i].stress.K += sbp[i].stress.dK * half_dt;
				} else if(sedov_phase1_on()){
					phase1_half_kick(sbp+i, half_dt, axk, ayk);
				} else {
					sbp[i].vx += (sbp[i].ax + axk) * half_dt;
					sbp[i].vy += (sbp[i].ay + ayk) * half_dt;
					sbp[i].ie += sbp[i].die             * half_dt;
					sbp[i].stress.K += sbp[i].stress.dK * half_dt;
				}
			} else {
				sbp[i].vx = sbp[i].vy = 0;
			}
		}
	}
	if(native_u64_kdk && kdk_u64_bad){
		fprintf(stderr,"[U64_KDK_POSITIVITY] second half-kick produced invalid/nonpositive U; no clipping or floor applied\n");
		MPI_Abort(MPI_COMM(simpar),99);
	}

	_t0 = MPI_Wtime();
	postStage(simpar);
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] Q after 2nd postStage\n"); fflush(stderr); }
	_t_post += MPI_Wtime() - _t0;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	}

	free(kdk_volume_start);
	kdk_volume_start=NULL;
	migrateTreeVorork4Particles(simpar);
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] R after migrate\n"); fflush(stderr); }

	/* Centroidal steering (av_mode=5 mesh regularization) */
	if(av_mode == 5 && GAS_FCENTROID(simpar) > 0){
		exam2d_centroidShift(simpar, paddingAllTreeParticles,
				find2DNeighborBP, find2DCellBP, mkLinkedList2D);
	}

	/* Refresh volume & density after migration/centroidShift */
	exam2dUpdateVol(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);
	if(MYID(simpar)==0){ fprintf(stderr,"[KDK_DBG] S after end-of-step exam2dUpdateVol\n"); fflush(stderr); }

	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* Update w2 */
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
			if(GAS_Kappa(simpar) < 0){
				sbp[i].w2 = -GAS_Kappa(simpar);
			}
			else if(GAS_Kappa(simpar) > 0){
				sbp[i].w2hydro = getw2forHydroParticle(simpar,(treevorork4particletype*)(sbp+i),Dtime);
				applyW2Controls(simpar, (treevorork4particletype*)(sbp+i), Dtime);
			}
		}
	}

	if(sedov_phase1_on()){
		double vmin_l = 1e300, rhomax_l = 0, etot_l = 0;
		int nneg_l = 0, ncell_l = 0;
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
			double V = (double)sbp[i].volume;
			double m = (double)sbp[i].mass;
			double rho = (V > 0) ? m/V : 0;
			double ke = 0.5*m*((double)sbp[i].vx*(double)sbp[i].vx
					+ (double)sbp[i].vy*(double)sbp[i].vy);
			if(V < vmin_l) vmin_l = V;
			if(rho > rhomax_l) rhomax_l = rho;
			etot_l += (double)sbp[i].ie + ke;
			if(sbp[i].ie <= 0) nneg_l++;
			ncell_l++;
		}
		double vmin_g, rhomax_g, etot_g;
		int nneg_g, ncell_g;
		MPI_Allreduce(&vmin_l, &vmin_g, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM(simpar));
		MPI_Allreduce(&rhomax_l, &rhomax_g, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM(simpar));
		MPI_Allreduce(&etot_l, &etot_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&nneg_l, &nneg_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
		MPI_Allreduce(&ncell_l, &ncell_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
		long long npair_l = gfs_pair_face_ends, npair_g = 0;
		MPI_Allreduce(&npair_l, &npair_g, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM(simpar));
		if(MYID(simpar)==0){
			static double E0 = -1;
			static int p1step = 0;
			p1step++;
			if(E0 < 0) E0 = etot_g;
			double nx = (double)NX(simpar);
			double vnorm = vmin_g * nx * nx;
			fprintf(stderr,
				"[PHASE1] step=%d dt=%.3e Vmin=%.3e Vmin*Nx2=%.3e rho_max=%.3e E=%.6e dE/E0=%.3e n_neg=%d/%d n_clip=%d n_pair=%lld\n",
				p1step, (double)Dtime, vmin_g, vnorm, rhomax_g, etot_g,
				(E0 != 0 ? (etot_g-E0)/E0 : 0), nneg_g, ncell_g, phase1_ie_clips,
				(long long)npair_g);
			fflush(stderr);
		}
	}

	/* Floor energy of the refresh below, and the clip ledger of this step. */
	double kdke_floor_l = 0;
	if(sedov_phase1_on() && GAS_ENTROPY_MODE(simpar) != 1){
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
			if(sbp[i].ie <= 0)
				kdke_floor_l += 1e-6*(double)sbp[i].volume/(double)(Gamma-1) - (double)sbp[i].ie;
		}
	}
	if(sedov_phase1_on()){
		double loc[5], glb[5];
		double ep_l = 0;
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)) continue;
			ep_l += (double)sbp[i].mass*(double)kepler_phi(sbp[i].x, sbp[i].y);
		}
		loc[0] = phase1_clip_dke; loc[1] = phase1_clip_inj; loc[2] = phase1_clip_dL;
		loc[3] = (double)phase1_clip_events; loc[4] = kdke_floor_l;
		MPI_Allreduce(loc, glb, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		double ep_g;
		MPI_Allreduce(&ep_l, &ep_g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM(simpar));
		int nclip_g = 0;
		MPI_Allreduce(&phase1_ie_clips, &nclip_g, 1, MPI_INT, MPI_SUM, MPI_COMM(simpar));
		phase1_clip_dke = phase1_clip_inj = phase1_clip_dL = 0;
		phase1_clip_events = 0;
		if(MYID(simpar)==0){
			static double inj_cum = 0, dke_cum = 0, fl_cum = 0;
			static int st = 0;
			st++;
			inj_cum += glb[1]; dke_cum += glb[0]; fl_cum += glb[4];
			/* E_pot is the central-mass potential energy. E in [PHASE1]
			 * excludes it, so E + E_pot is the conserved total. */
			fprintf(stderr,
				"[PHASE1E] step=%d E_pot=%.6e clip_ev=%.0f n_clip_all=%d clip_dKE=%.3e clip_inj=%.3e clip_dL=%.3e floor_inj=%.3e cum_dKE=%.3e cum_inj=%.3e cum_floor=%.3e\n",
				st, ep_g, glb[3], nclip_g, glb[0], glb[1], glb[2], glb[4],
				dke_cum, inj_cum, fl_cum);
			fflush(stderr);
		}
	}

	/* Pressure/csound refresh */
	{
		int entropy_mode = GAS_ENTROPY_MODE(simpar);
		postype K_floor = GAS_K_FLOOR(simpar);
		int kdk_eos_bad=0;
#ifdef _OPENMP
#pragma omp parallel for reduction(max:kdk_eos_bad)
#endif
		for(i=0;i<VORO_NP(simpar);i++){
			if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
				if(native_u64_kdk){
					double U=sbp[i].weight_thermal.U;
					double V=sbp[i].weight_thermal.V;
					if(!(U>0) || !(V>0) || !isfinite(U) || !isfinite(V)){
						kdk_eos_bad=1;
						continue;
					}
					double rho=(double)sbp[i].mass/V;
					double P=(Gamma-1.0)*U/V;
					if(!(rho>0) || !(P>0) || !isfinite(rho) || !isfinite(P)){
						kdk_eos_bad=1;
						continue;
					}
					sbp[i].ie=(float)U;
					sbp[i].volume=(postype)V;
					sbp[i].den=(postype)rho;
					sbp[i].pressure=(postype)P;
					sbp[i].csound=(postype)sqrt(Gamma*P/rho);
				} else {
					sbp[i].den = sbp[i].mass/sbp[i].volume;
					if(entropy_mode == 1){
						if(sbp[i].stress.K < K_floor) sbp[i].stress.K = K_floor;
						sbp[i].pressure = sbp[i].stress.K * pow((double)sbp[i].den, (double)Gamma);
						sbp[i].ie = sbp[i].pressure * sbp[i].volume / (Gamma-1);
					} else {
						sbp[i].pressure = sbp[i].ie/sbp[i].volume * (Gamma-1);
						if(sbp[i].pressure <= 0){
							sbp[i].pressure = 1e-6;
							sbp[i].ie = sbp[i].pressure * sbp[i].volume / (Gamma-1);
						}
					}
					sbp[i].csound = sqrt(Gamma*sbp[i].pressure/sbp[i].den);
				}
			}
			else {
				sbp[i].vx = sbp[i].vy = 0;
				sbp[i].w2 = sbp[i].rk4.w2backup;
			}
		}
		if(kdk_eos_bad) kdk_u64_bad=1;
	}
	if(native_u64_kdk && kdk_u64_bad){
		fprintf(stderr,"[U64_KDK_POSITIVITY] final geometry/EOS state invalid; no floor applied\n");
		MPI_Abort(MPI_COMM(simpar),99);
	}

	if(native_u64_kdk){
		double ehyd_l=0, epot_l=0, umin_l=HUGE_VAL, vmin64_l=HUGE_VAL;
		double ehyd_g=0, epot_g=0, umin_g=0, vmin64_g=0;
		int bad_l=0, bad_g=0;
		for(i=0;i<VORO_NP(simpar);i++){
			if(!targetBP((treevorork4particletype*)(sbp+i),Lx,Ly))continue;
			double U=sbp[i].weight_thermal.U,V=sbp[i].weight_thermal.V;
			double m=(double)sbp[i].mass;
			if(!(U>0) || !(V>0) || !isfinite(U) || !isfinite(V)){bad_l++;continue;}
			double dx=(double)sbp[i].x,dy=(double)sbp[i].y;
			/* kepler_phi uses the configured central-mass location and softening. */
			ehyd_l += U+0.5*m*((double)sbp[i].vx*sbp[i].vx+(double)sbp[i].vy*sbp[i].vy);
			epot_l += m*(double)kepler_phi((postype)dx,(postype)dy);
			if(U<umin_l)umin_l=U;
			if(V<vmin64_l)vmin64_l=V;
		}
		MPI_Allreduce(&ehyd_l,&ehyd_g,1,MPI_DOUBLE,MPI_SUM,MPI_COMM(simpar));
		MPI_Allreduce(&epot_l,&epot_g,1,MPI_DOUBLE,MPI_SUM,MPI_COMM(simpar));
		MPI_Allreduce(&umin_l,&umin_g,1,MPI_DOUBLE,MPI_MIN,MPI_COMM(simpar));
		MPI_Allreduce(&vmin64_l,&vmin64_g,1,MPI_DOUBLE,MPI_MIN,MPI_COMM(simpar));
		MPI_Allreduce(&bad_l,&bad_g,1,MPI_INT,MPI_SUM,MPI_COMM(simpar));
		static int audit_steps=0;
		double etot=ehyd_g+epot_g;
		if(MYID(simpar)==0){
			audit_steps++;
			fprintf(stderr,"[U64_KDK_AUDIT] step=%d t=%.17g dt=%.9e Ehyd=%.15e Epot=%.15e Etot=%.15e dEtot/|Etot0|=%.9e Umin=%.9e Vmin=%.9e invalid=%d clips=%ld floors=0\n",
				audit_steps,gfs_rk4_context_time+(double)Dtime,(double)Dtime,
				ehyd_g,epot_g,etot,(etot-native_u64_kdk_etot0)/fmax(fabs(native_u64_kdk_etot0),1e-300),
				umin_g,vmin64_g,bad_g,phase1_clip_events);
			fflush(stderr);
		}
		if(bad_g || phase1_clip_events!=0 || phase1_ie_clips!=0){
			fprintf(stderr,"[U64_KDK_AUDIT] strict state/clip gate failed\n");
			MPI_Abort(MPI_COMM(simpar),99);
		}
	}

	/* CD10 alpha update */
	if(av_mode >= 1){
		update_alpha_cd_2d(simpar, Dtime);
	}

	_t_fin = MPI_Wtime() - _t0;
	{
		static int _step_timer = 0;
		_step_timer++;

		/* [K_DIAG] entropy_mode per-step diagnostic. Tracks K floor
		 * saturation, |dK| spike, vsig spike — to localize where the
		 * GPU+entropy_mode dt-collapse originates (Sedov2D Nx=512). */
		{
			int em_diag = GAS_ENTROPY_MODE(simpar);
			postype Kf_diag = GAS_K_FLOOR(simpar);
			double Kmin_loc = 1e300, Kmax_loc = 0;
			double absdKmax_loc = 0, vsigmax_loc = 0;
			double Pmin_loc = 1e300, Pmax_loc = 0;
			double csmax_loc = 0;
			int nfloor_loc = 0, ntot_loc = 0;
			ptrdiff_t ii;
			for(ii = 0; ii < VORO_NP(simpar); ii++){
				if(!targetBP((treevorork4particletype*)(sbp+ii), Lx, Ly)) continue;
				double Kv = (double)sbp[ii].stress.K;
				double dKv = (double)sbp[ii].stress.dK;
				double vs = (double)sbp[ii].stress.vsig_max;
				double Pv = (double)sbp[ii].pressure;
				double cs = (double)sbp[ii].csound;
				if(Kv < Kmin_loc) Kmin_loc = Kv;
				if(Kv > Kmax_loc) Kmax_loc = Kv;
				if(Pv < Pmin_loc) Pmin_loc = Pv;
				if(Pv > Pmax_loc) Pmax_loc = Pv;
				if(cs > csmax_loc) csmax_loc = cs;
				double adk = fabs(dKv);
				if(adk > absdKmax_loc) absdKmax_loc = adk;
				if(vs > vsigmax_loc) vsigmax_loc = vs;
				if(em_diag == 1 && Kv <= Kf_diag*1.0001) nfloor_loc++;
				ntot_loc++;
			}
			double Kmin_g, Kmax_g, absdKmax_g, vsigmax_g;
			double Pmin_g, Pmax_g, csmax_g;
			int nfloor_g, ntot_g;
			MPI_Allreduce(&Kmin_loc,    &Kmin_g,    1, MPI_DOUBLE, MPI_MIN, MPI_COMM(simpar));
			MPI_Allreduce(&Kmax_loc,    &Kmax_g,    1, MPI_DOUBLE, MPI_MAX, MPI_COMM(simpar));
			MPI_Allreduce(&Pmin_loc,    &Pmin_g,    1, MPI_DOUBLE, MPI_MIN, MPI_COMM(simpar));
			MPI_Allreduce(&Pmax_loc,    &Pmax_g,    1, MPI_DOUBLE, MPI_MAX, MPI_COMM(simpar));
			MPI_Allreduce(&csmax_loc,   &csmax_g,   1, MPI_DOUBLE, MPI_MAX, MPI_COMM(simpar));
			MPI_Allreduce(&absdKmax_loc,&absdKmax_g,1, MPI_DOUBLE, MPI_MAX, MPI_COMM(simpar));
			MPI_Allreduce(&vsigmax_loc, &vsigmax_g, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM(simpar));
			MPI_Allreduce(&nfloor_loc,  &nfloor_g,  1, MPI_INT,    MPI_SUM, MPI_COMM(simpar));
			MPI_Allreduce(&ntot_loc,    &ntot_g,    1, MPI_INT,    MPI_SUM, MPI_COMM(simpar));
			if(MYID(simpar) == 0){
				fprintf(stderr,
					"[K_DIAG] step=%d em=%d K=[%.3e..%.3e] P=[%.3e..%.3e] csmax=%.3e |dK|max=%.3e vsig_max=%.3e floor=%d/%d Dtime=%.3e\n",
					_step_timer, em_diag, Kmin_g, Kmax_g, Pmin_g, Pmax_g, csmax_g,
					absdKmax_g, vsigmax_g, nfloor_g, ntot_g, Dtime);
				fflush(stderr);
			}
		}

		double _t_total = _t_update + _t_force + _t_post + _t_fin;
		if(MYID(simpar) == 0)
			printf("[CPU step %d KDK] update=%.1fs force=%.1fs post=%.1fs final=%.1fs | total=%.1fs Dtime=%.3e\n",
				_step_timer, _t_update, _t_force, _t_post, _t_fin, _t_total, Dtime);
		fflush(stdout);
	}

	return Dtime;
}

/* ================================================================
 *  exam2d_vph_rk4_int_lagmfm (av_mode=4):
 *    **KDK leapfrog** integrator (replaces RK4 — name kept for compat).
 *    Matches GIZMO hydro_toplevel.c structure: 2 density+force evals per
 *    step vs RK4's 4 → half the work, Hopkins-reference scheme.
 *
 *    Flow:
 *      1) force eval → (a_n, du_n, Dtime_CFL)
 *      2) half-kick:  v += 0.5·Dtime·a_n;  ie += 0.5·Dtime·du_n
 *      3) drift:      x += Dtime·v  (using half-kicked v)
 *      4) postStage + migrate + re-pad
 *      5) force eval at new state → (a_{n+1}, du_{n+1})
 *      6) half-kick:  v += 0.5·Dtime·a_{n+1};  ie += 0.5·Dtime·du_{n+1}
 *
 *    Uses the SAME Dtime from step 1 throughout (second eval's CFL suggestion
 *    would be used by next call — consistent with single-step leapfrog).
 * ================================================================ */
double exam2d_vph_rk4_int_lagmfm(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
			void (*)(SimParameters *, postype)),
		void (*postStage)(SimParameters *)
		){
	treevorostressrk4particletype *sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	postype xmin,ymin,xmax,ymax,OrderOfAccuracy;
	postype Courant = GAS_COURANT(simpar);
	postype Gamma = GAS_GAMMA(simpar);
	int av_mode = GAS_AVMODE(simpar);
	(void)av_mode;

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	xmin = Xmin_HydroExam(simpar)-cellsize;
	ymin = Ymin_HydroExam(simpar)-cellsize;
	xmax = Xmax_HydroExam(simpar)+cellsize;
	ymax = Ymax_HydroExam(simpar)+cellsize;

	OrderOfAccuracy = VoroAccuracyOrder(simpar);

	int i;
	postype Dtime, dt;
	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;

	for(i=0;i<VORO_NP(simpar);i++) {
		sbp[i].w2old = sbp[i].w2;
		sbp[i].rk4.w2backup = sbp[i].w2;
	}
	for(i=0;i<VORO_NP(simpar);i++)
		sbp[i].stress.vsig_max = 0;

	/* === Stage 1: force eval at current state === */
#ifdef USE_CUDA
	if (GAS_GPU_ENABLED(simpar)) {
		updateDenW2Pressure2D_LagMFM_GPU(simpar, xmin,ymin,xmax,ymax,
				Gamma, paddingAllTreeParticles, mkLinkedList2D, 1);
		lagmfm_w2_post_density(simpar, 1);
		Dtime = getAccVoro2D_LagMFM_GPU(simpar, xmin,ymin,xmax,ymax,
				OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles, mkLinkedList2D);
	} else
#endif
	{
		updateDenW2Pressure2D_LagMFM(simpar, xmin,ymin,xmax,ymax,
				Gamma, paddingAllTreeParticles, mkLinkedList2D, 1);
		Dtime = getAccVoro2D_LagMFM(simpar, xmin,ymin,xmax,ymax,
				OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles, mkLinkedList2D);
	}
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* Half-kick with a_n, du_n */
	postype half_dt = 0.5 * Dtime;
	postype accx_ext = GAS_ACCX(simpar), accy_ext = GAS_ACCY(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].vx += (sbp[i].ax + accx_ext) * half_dt;
		sbp[i].vy += (sbp[i].ay + accy_ext) * half_dt;
		sbp[i].ie += sbp[i].die             * half_dt;
#if defined(LAGMFV)
		/* MFV: update particle mass from accumulated flux (half-step). */
		sbp[i].mass += sbp[i].stress.mass_flux_accum * half_dt;
		if(sbp[i].mass < 1e-30) sbp[i].mass = 1e-30;
#endif
	}

	/* Full drift with half-kicked v */
	for(i=0;i<VORO_NP(simpar);i++){
		sbp[i].x += sbp[i].vx * Dtime;
		sbp[i].y += sbp[i].vy * Dtime;
	}

	postStage(simpar);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++) sbp[i].w2 = sbp[i].rk4.w2backup;
	for(i=0;i<VORO_NP(simpar);i++) sbp[i].stress.vsig_max = 0;

	/* === Stage 2: force eval at drifted state, then second half-kick === */
#ifdef USE_CUDA
	if (GAS_GPU_ENABLED(simpar)) {
		updateDenW2Pressure2D_LagMFM_GPU(simpar, xmin,ymin,xmax,ymax,
				Gamma, paddingAllTreeParticles, mkLinkedList2D, Dtime);
		lagmfm_w2_post_density(simpar, Dtime);
		dt = getAccVoro2D_LagMFM_GPU(simpar, xmin,ymin,xmax,ymax,
				OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles, mkLinkedList2D);
	} else
#endif
	{
		updateDenW2Pressure2D_LagMFM(simpar, xmin,ymin,xmax,ymax,
				Gamma, paddingAllTreeParticles, mkLinkedList2D, Dtime);
		dt = getAccVoro2D_LagMFM(simpar, xmin,ymin,xmax,ymax,
				OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles, mkLinkedList2D);
	}
	(void)dt;
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* Second half-kick with a_{n+1}, du_{n+1} */
	for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
			sbp[i].vx += (sbp[i].ax + accx_ext) * half_dt;
			sbp[i].vy += (sbp[i].ay + accy_ext) * half_dt;
			sbp[i].ie += sbp[i].die             * half_dt;
#if defined(LAGMFV)
			sbp[i].mass += sbp[i].stress.mass_flux_accum * half_dt;
			if(sbp[i].mass < 1e-30) sbp[i].mass = 1e-30;
#endif
		} else {
			sbp[i].vx = 0;
			sbp[i].vy = 0;
		}
	}

	postStage(simpar);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	migrateTreeVorork4Particles(simpar);
	sbp = (treevorostressrk4particletype*)VORORK4_TBP(simpar);

	/* Refresh w2 */
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
			if(GAS_Kappa(simpar) < 0){
				sbp[i].w2 = -GAS_Kappa(simpar);
			}
			else if(GAS_Kappa(simpar) > 0){
				sbp[i].w2hydro = getw2forHydroParticle(simpar,(treevorork4particletype*)(sbp+i),Dtime);
				applyW2Controls(simpar, (treevorork4particletype*)(sbp+i), Dtime);
			}
		}
	}

	/* Pressure/csound refresh (volume already updated by last density pass) */
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP((treevorork4particletype*)(sbp+i), Lx, Ly)){
			if(sbp[i].volume <= 0) sbp[i].volume = cellsize*cellsize;
			sbp[i].den = sbp[i].mass/sbp[i].volume;
			sbp[i].pressure = sbp[i].ie/sbp[i].volume * (Gamma-1);
			if(sbp[i].pressure <= 0){
				sbp[i].pressure = 1e-6;
				sbp[i].ie = sbp[i].pressure * sbp[i].volume / (Gamma-1);
			}
			sbp[i].csound = sqrt(Gamma*sbp[i].pressure/sbp[i].den);
		}
		else {
			sbp[i].vx = sbp[i].vy = 0;
			sbp[i].w2 = sbp[i].rk4.w2backup;
		}
	}

	/* CD10 alpha update */
	update_alpha_cd_2d(simpar, Dtime);

	return Dtime;
}

/* ================================================================
 *  exam2d_vph_rk4_int_kNN:
 *  RK4 integrator using k-NN tree search instead of cell-based search.
 *  No cell callbacks needed — uses buildTree2D + kNN functions.
 * ================================================================ */
double exam2d_vph_rk4_int_kNN(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		int (*skipBP)(treevorork4particletype *),
		void (*postStage)(SimParameters *)
		){
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	size_t p_sz = TVORORK4_DDINFO(simpar)[0].n_size;
	postype xmin, ymin, xmax, ymax, OrderOfAccuracy;
	postype Courant = GAS_COURANT(simpar);
	postype Gamma = GAS_GAMMA(simpar);

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	xmin = Xmin_HydroExam(simpar)-cellsize;
	ymin = Ymin_HydroExam(simpar)-cellsize;
	xmax = Xmax_HydroExam(simpar)+cellsize;
	ymax = Ymax_HydroExam(simpar)+cellsize;

	OrderOfAccuracy = VoroAccuracyOrder(simpar);

	int i;
	postype Dtime, dt;
	postype Lx = SIMBOX(simpar).x.max;
	postype Ly = SIMBOX(simpar).y.max;

	/* Debug: check ie at very start of RK4 */
	DEBUGPRINT("P%d RK4 start: np=%d bp=%p bp[0] ie=%g vol=%g pos=(%g,%g) PINDX=%ld\n",
		MYID(simpar), VORO_NP(simpar), (void*)bp, bp->ie, bp->volume, bp->x, bp->y, PINDX(bp));

	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->w2old = bpi->w2;
		bpi->rk4.w2backup = bpi->w2;
	}

	/* ---- RK4 Stage 1 ---- */
	{
		TStruct *tree; TPtlStruct *ptl; int nptl;
		buildTree2D(simpar, paddingAllTreeParticles, skipBP, &tree, &ptl, &nptl);
		bp = VORORK4_TBP(simpar);
		updateDenW2Pressure2D_kNN(simpar, xmin, ymin, xmax, ymax, Gamma,
				tree, ptl, nptl, 1, skipBP);
		Dtime = getAccVoro2D_kNN(simpar, xmin, ymin, xmax, ymax,
				OrderOfAccuracy, Courant, Gamma, tree, ptl, nptl, skipBP);
		my_free(ptl); my_free(tree); my_free(VORORK4_TBPP(simpar));
	}
	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->rk4.k1x = bpi->vx*Dtime;
		bpi->rk4.k1y = bpi->vy*Dtime;
		bpi->rk4.k1vx = (bpi->ax + GAS_ACCX(simpar))*Dtime;
		bpi->rk4.k1vy = (bpi->ay + GAS_ACCY(simpar))*Dtime;
		bpi->rk4.k1ie = bpi->die*Dtime;
	}
	/* RK4 second half-step */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->x += bpi->rk4.k1x*0.5;
		bpi->y += bpi->rk4.k1y*0.5;
		bpi->vx += bpi->rk4.k1vx*0.5;
		bpi->vy += bpi->rk4.k1vy*0.5;
		bpi->ie += bpi->rk4.k1ie*0.5;
	}
	postStage(simpar);
	bp = VORORK4_TBP(simpar);
	/* ---- RK4 Stage 2 ---- */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->w2 = bpi->rk4.w2backup;
	}
	{
		TStruct *tree; TPtlStruct *ptl; int nptl;
		buildTree2D(simpar, paddingAllTreeParticles, skipBP, &tree, &ptl, &nptl);
		updateDenW2Pressure2D_kNN(simpar, xmin, ymin, xmax, ymax, Gamma,
				tree, ptl, nptl, Dtime, skipBP);
		dt = getAccVoro2D_kNN(simpar, xmin, ymin, xmax, ymax,
				OrderOfAccuracy, Courant, Gamma, tree, ptl, nptl, skipBP);
		my_free(ptl); my_free(tree); my_free(VORORK4_TBPP(simpar));
	}

	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->rk4.k2x = bpi->vx*Dtime;
		bpi->rk4.k2y = bpi->vy*Dtime;
		bpi->rk4.k2vx = (bpi->ax + GAS_ACCX(simpar))*Dtime;
		bpi->rk4.k2vy = (bpi->ay + GAS_ACCY(simpar))*Dtime;
		bpi->rk4.k2ie = bpi->die*Dtime;
	}
	/* RK4 third half-step */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->x += (bpi->rk4.k2x-bpi->rk4.k1x)*0.5;
		bpi->y += (bpi->rk4.k2y-bpi->rk4.k1y)*0.5;
		bpi->vx += (bpi->rk4.k2vx-bpi->rk4.k1vx)*0.5;
		bpi->vy += (bpi->rk4.k2vy-bpi->rk4.k1vy)*0.5;
		bpi->ie += (bpi->rk4.k2ie-bpi->rk4.k1ie)*0.5;
	}
	postStage(simpar);
	bp = VORORK4_TBP(simpar);

	/* ---- RK4 Stage 3 ---- */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->w2 = bpi->rk4.w2backup;
	}
	{
		TStruct *tree; TPtlStruct *ptl; int nptl;
		buildTree2D(simpar, paddingAllTreeParticles, skipBP, &tree, &ptl, &nptl);
		updateDenW2Pressure2D_kNN(simpar, xmin, ymin, xmax, ymax, Gamma,
				tree, ptl, nptl, Dtime, skipBP);
		dt = getAccVoro2D_kNN(simpar, xmin, ymin, xmax, ymax,
				OrderOfAccuracy, Courant, Gamma, tree, ptl, nptl, skipBP);
		my_free(ptl); my_free(tree); my_free(VORORK4_TBPP(simpar));
	}

	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->rk4.k3x = bpi->vx*Dtime;
		bpi->rk4.k3y = bpi->vy*Dtime;
		bpi->rk4.k3vx = (bpi->ax + GAS_ACCX(simpar))*Dtime;
		bpi->rk4.k3vy = (bpi->ay + GAS_ACCY(simpar))*Dtime;
		bpi->rk4.k3ie = bpi->die*Dtime;
	}
	/* RK4 fourth full-step */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->x += bpi->rk4.k3x - bpi->rk4.k2x*0.5;
		bpi->y += bpi->rk4.k3y - bpi->rk4.k2y*0.5;
		bpi->vx += bpi->rk4.k3vx - bpi->rk4.k2vx*0.5;
		bpi->vy += bpi->rk4.k3vy - bpi->rk4.k2vy*0.5;
		bpi->ie += bpi->rk4.k3ie - bpi->rk4.k2ie*0.5;
	}
	postStage(simpar);
	bp = VORORK4_TBP(simpar);

	/* ---- RK4 Stage 4 ---- */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->w2 = bpi->rk4.w2backup;
	}
	{
		TStruct *tree; TPtlStruct *ptl; int nptl;
		buildTree2D(simpar, paddingAllTreeParticles, skipBP, &tree, &ptl, &nptl);
		updateDenW2Pressure2D_kNN(simpar, xmin, ymin, xmax, ymax, Gamma,
				tree, ptl, nptl, Dtime, skipBP);
		dt = getAccVoro2D_kNN(simpar, xmin, ymin, xmax, ymax,
				OrderOfAccuracy, Courant, Gamma, tree, ptl, nptl, skipBP);
		my_free(ptl); my_free(tree); my_free(VORORK4_TBPP(simpar));
	}

	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->rk4.k4x = bpi->vx*Dtime;
		bpi->rk4.k4y = bpi->vy*Dtime;
		bpi->rk4.k4vx = (bpi->ax + GAS_ACCX(simpar))*Dtime;
		bpi->rk4.k4vy = (bpi->ay + GAS_ACCY(simpar))*Dtime;
		bpi->rk4.k4ie = bpi->die*Dtime;
	}
	/* Rollback k3 step */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->x -= bpi->rk4.k3x;
		bpi->y -= bpi->rk4.k3y;
		bpi->vx -= bpi->rk4.k3vx;
		bpi->vy -= bpi->rk4.k3vy;
		bpi->ie -= bpi->rk4.k3ie;
	}
	postStage(simpar);
	bp = VORORK4_TBP(simpar);

	/* Final RK4 combination */
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		bpi->w2 = bpi->rk4.w2backup;
	}
	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		if(targetBP(bpi, Lx, Ly)){
			bpi->x  += (bpi->rk4.k1x +2*bpi->rk4.k2x +2*bpi->rk4.k3x +bpi->rk4.k4x )/6.;
			bpi->y  += (bpi->rk4.k1y +2*bpi->rk4.k2y +2*bpi->rk4.k3y +bpi->rk4.k4y )/6.;
			bpi->vx += (bpi->rk4.k1vx+2*bpi->rk4.k2vx+2*bpi->rk4.k3vx+bpi->rk4.k4vx)/6.;
			bpi->vy += (bpi->rk4.k1vy+2*bpi->rk4.k2vy+2*bpi->rk4.k3vy+bpi->rk4.k4vy)/6.;
			bpi->ie += (bpi->rk4.k1ie+2*bpi->rk4.k2ie+2*bpi->rk4.k3ie+bpi->rk4.k4ie)/6.;
		}
	}
	postStage(simpar);
	bp = VORORK4_TBP(simpar);
	migrateTreeVorork4Particles(simpar);

	/* Update volume & density with final positions — uses cell-based method */
	exam2dUpdateVol(simpar, paddingAllTreeParticles,
			searchCellRk4Neighbors2D, findCellRk4BP2D, mkLinkedList2D_oExam);

	bp = VORORK4_TBP(simpar);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		if(targetBP(bpi, Lx, Ly)){
			if(GAS_Kappa(simpar) < 0){
				bpi->w2 = -GAS_Kappa(simpar);
			}
			else if(GAS_Kappa(simpar) > 0){
				bpi->w2hydro = getw2forHydroParticle(simpar, bpi, Dtime);
				applyW2Controls(simpar, bpi, Dtime);
			}
		}
	}
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for(i=0;i<VORO_NP(simpar);i++){
		treevorork4particletype *bpi = (treevorork4particletype*)((char*)bp + i*p_sz);
		if(targetBP(bpi, Lx, Ly)){
			bpi->den = bpi->mass/bpi->volume;
			bpi->pressure = bpi->ie/bpi->volume * (Gamma-1);
			if(bpi->pressure <= 0){
				bpi->pressure = 1e-6;
				bpi->ie = bpi->pressure * bpi->volume / (Gamma-1);
			}
			bpi->csound = sqrt(Gamma*bpi->pressure/bpi->den);
		}
	}

	return Dtime;
}

double exam2d_vph_rk4_int_rt(
		SimParameters *simpar,
		void (*paddingAllTreeParticles)(SimParameters *, postype),
		double (*measureW2)(SimParameters *, postype, postype, postype),
		Voro2D_point *(*find2DNeighborBP)(SimParameters *, int, int, int *),
		treevorork4particletype *(*find2DCellBP)(SimParameters *, int , int , int *),
		int (*targetBP)(treevorork4particletype*, postype, postype),
		void mkLinkedList2D(SimParameters *, postype, postype , postype , postype , postype,
//			void pddingAllTreeParticles(SimParameters *, postype))
			void (*)(SimParameters *, postype))
		){
	treevorork4particletype *bp = VORORK4_TBP(simpar);
	postype xmin,ymin,xmax,ymax,OrderOfAccuracy;
	postype Courant = GAS_COURANT(simpar);
	postype Gamma = GAS_GAMMA(simpar);

	postype cellsize = BASICCELL_CELLWIDTH(simpar);
	xmin = Xmin_HydroExam(simpar)-cellsize;
	ymin = Ymin_HydroExam(simpar)-cellsize;
	xmax = Xmax_HydroExam(simpar)+cellsize;
	ymax = Ymax_HydroExam(simpar)+cellsize;

	OrderOfAccuracy = VoroAccuracyOrder(simpar);
//	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has x/y minmax= %g %g : %g %g ::: %g\n", MYID(simpar), xmin,ymin,xmax,ymax, cellsize);
//
	int nx,ny;
	nx = NX(simpar);
	ny = NY(simpar);


    int i;
    postype Dtime,dt;
    postype Lx = SIMBOX(simpar).x.max;
    postype Ly = SIMBOX(simpar).y.max;

	for(i=0;i<VORO_NP(simpar);i++) {
		bp[i].w2old = bp[i].w2;
		bp[i].rk4.w2backup = bp[i].w2;
	}
	// Runge-Kutta 4-th order time evolution of r and vr
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D,1);
//	MPI_Barrier(MPI_COMM(simpar)); if(MYID(simpar)==0) DEBUGPRINT("P%d has passed updateDenW2P...()\n", MYID(simpar));
    Dtime = getAccVoro2D_rt(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma, paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);


	bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){ 
		bp[i].rk4.k1x = bp[i].vx*Dtime;
        bp[i].rk4.k1y = bp[i].vy*Dtime;
        bp[i].rk4.k1vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k1vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k1ie = bp[i].die*Dtime;
    }
    // RK4 second
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += bp[i].rk4.k1x*0.5;
        bp[i].y += bp[i].rk4.k1y*0.5;
        bp[i].vx += bp[i].rk4.k1vx*0.5;
        bp[i].vy += bp[i].rk4.k1vy*0.5;
        bp[i].ie += bp[i].rk4.k1ie*0.5;
		if(bp[i].ie <0) DEBUGPRINT("P%d has p(%ld,%ld) : ie= %g, die= %g :: x,y= %g %g vx,y = %g %g\n", MYID(simpar), PINDX(bp+i)%nx, PINDX(bp+i)/nx, bp[i].ie, bp[i].die, bp[i].x, bp[i].y, bp[i].vx, bp[i].vy);
        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }

	migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
    dt = getAccVoro2D_rt(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
        paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
	bp = VORORK4_TBP(simpar);
	for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k2x = bp[i].vx*Dtime;
        bp[i].rk4.k2y = bp[i].vy*Dtime;
        bp[i].rk4.k2vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k2vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k2ie = bp[i].die*Dtime;
    }
    // RK4 third
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += (bp[i].rk4.k2x-bp[i].rk4.k1x)*0.5;
        bp[i].y += (bp[i].rk4.k2y-bp[i].rk4.k1y)*0.5;
        bp[i].vx += (bp[i].rk4.k2vx-bp[i].rk4.k1vx)*0.5;
        bp[i].vy += (bp[i].rk4.k2vy-bp[i].rk4.k1vy)*0.5;
        bp[i].ie += (bp[i].rk4.k2ie-bp[i].rk4.k1ie)*0.5;
		if(bp[i].ie <0) DEBUGPRINT("P%d has p(%ld,%ld) : ie= %g, die= %g %g :: x,y= %g %g vx,y = %g %g\n", MYID(simpar), PINDX(bp+i)%nx, PINDX(bp+i)/nx, bp[i].ie, bp[i].rk4.k2ie, bp[i].rk4.k1ie, bp[i].x, bp[i].y, bp[i].vx, bp[i].vy);

        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
    // migrate particles between mpi ranks
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);
	dt = getAccVoro2D_rt(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
		paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k3x = bp[i].vx*Dtime;
        bp[i].rk4.k3y = bp[i].vy*Dtime;
        bp[i].rk4.k3vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k3vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k3ie = bp[i].die*Dtime;
    }
    // RK4 fourth
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x += bp[i].rk4.k3x - bp[i].rk4.k2x*0.5; 
		bp[i].y += bp[i].rk4.k3y - bp[i].rk4.k2y*0.5; 
		bp[i].vx += bp[i].rk4.k3vx - bp[i].rk4.k2vx*0.5; 
		bp[i].vy += bp[i].rk4.k3vy - bp[i].rk4.k2vy*0.5; 
		bp[i].ie += bp[i].rk4.k3ie - bp[i].rk4.k2ie*0.5;
		if(bp[i].ie <0) DEBUGPRINT("P%d has p(%ld,%ld) : ie= %g, die= %g %g :: x,y= %g %g vx,y = %g %g\n", MYID(simpar), PINDX(bp+i)%nx, PINDX(bp+i)/nx, bp[i].ie, bp[i].rk4.k3ie, bp[i].rk4.k2ie, bp[i].x, bp[i].y, bp[i].vx, bp[i].vy);

        bp[i].x = fmod(bp[i].x+Lx, Lx);
		bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
    // migrate particles between mpi ranks
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
	updateDenW2Pressure2D(simpar,xmin,ymin,xmax,ymax,
			Gamma, paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,
			mkLinkedList2D, Dtime);



    dt = getAccVoro2D_rt(simpar, xmin, ymin, xmax, ymax,
        OrderOfAccuracy, Courant, Gamma,
		paddingAllTreeParticles,
        find2DNeighborBP, find2DCellBP,mkLinkedList2D);
    bp = VORORK4_TBP(simpar);
    for(i=0;i<VORO_NP(simpar);i++){
		bp[i].rk4.k4x = bp[i].vx*Dtime;
        bp[i].rk4.k4y = bp[i].vy*Dtime;
        bp[i].rk4.k4vx = (bp[i].ax + GAS_ACCX(simpar))*Dtime;
        bp[i].rk4.k4vy = (bp[i].ay + GAS_ACCY(simpar))*Dtime;
        bp[i].rk4.k4ie = bp[i].die*Dtime;
    }
    // migrate particles between mpi ranks
    for(i=0;i<VORO_NP(simpar);i++){
        bp[i].x -= bp[i].rk4.k3x;
        bp[i].y -= bp[i].rk4.k3y;
        bp[i].vx -= bp[i].rk4.k3vx;
        bp[i].vy -= bp[i].rk4.k3vy;
        bp[i].ie -= bp[i].rk4.k3ie;
        bp[i].x = fmod(bp[i].x+Lx, Lx);
        bp[i].y = fmod(bp[i].y+Ly, Ly);
    }
	// migrate particles between mpi ranks
    migrateTreeVorork4Particles(simpar);
	bp = VORORK4_TBP(simpar);

    // to finalize ke & ie updates 
	for(i=0;i<VORO_NP(simpar);i++) bp[i].w2= bp[i].rk4.w2backup;
    // Update position and velocity using RK4
	//
	//

    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly)) {
			bp[i].x  += (bp[i].rk4.k1x +2*bp[i].rk4.k2x +2*bp[i].rk4.k3x +bp[i].rk4.k4x )/6.; 
			bp[i].y  += (bp[i].rk4.k1y +2*bp[i].rk4.k2y +2*bp[i].rk4.k3y +bp[i].rk4.k4y )/6.; 
			bp[i].vx += (bp[i].rk4.k1vx+2*bp[i].rk4.k2vx+2*bp[i].rk4.k3vx+bp[i].rk4.k4vx)/6.; 
			bp[i].vy += (bp[i].rk4.k1vy+2*bp[i].rk4.k2vy+2*bp[i].rk4.k3vy+bp[i].rk4.k4vy)/6.; 
			bp[i].ie += (bp[i].rk4.k1ie+2*bp[i].rk4.k2ie+2*bp[i].rk4.k3ie+bp[i].rk4.k4ie)/6.;
		   if(bp[i].ie <0) DEBUGPRINT("P%d has p(%ld,%ld) : ie= %g, die= %g %g %g %g :: x,y= %g %g vx,y = %g %g\n", MYID(simpar), PINDX(bp+i)%nx, PINDX(bp+i)/nx, bp[i].ie, 
				   bp[i].rk4.k1ie, bp[i].rk4.k2ie, 
				   bp[i].rk4.k3ie, bp[i].rk4.k4ie, 
				   bp[i].x, bp[i].y, bp[i].vx, bp[i].vy);
	        bp[i].x = fmod(bp[i].x+Lx,Lx);
			bp[i].y = fmod(bp[i].y+Ly,Ly);
		}
    }

    // migrate particles between mpi ranks
    migrateTreeVorork4Particles(simpar);

	//centroid shift
	if(GAS_FCENTROID(simpar)>0) 
		exam2d_centroidShift(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);

	// update volume & density with one-step evolved positions 
    exam2dUpdateVol(simpar,paddingAllTreeParticles,find2DNeighborBP, find2DCellBP,mkLinkedList2D);

	bp = VORORK4_TBP(simpar);
	postype dmean = SIMBOX(simpar).x.max/NX(simpar);
	// split getw2forHydroParticle and pressure update because the former uses the latter.
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly))
		{
			if(GAS_Kappa(simpar) <0) { 
				bp[i].w2 = -GAS_Kappa(simpar); 
			} 
			else if (GAS_Kappa(simpar) >0){ 
          		bp[i].w2hydro = getw2forHydroParticle(simpar,(bp+i),Dtime);
				applyW2Controls(simpar, bp+i, Dtime);
			} 
		}
	}
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for(i=0;i<VORO_NP(simpar);i++){
		if(targetBP(bp+i, Lx, Ly))
		{
			bp[i].den = bp[i].mass/bp[i].volume; 
			bp[i].pressure = bp[i].ie/bp[i].volume * (Gamma-1); 
			bp[i].csound = sqrt(Gamma*bp[i].pressure/bp[i].den); 
			if(bp[i].volume ==0) 
				DEBUGPRINT("P%d has wrong volume at i= %d with den= %g at xy= %g %g\n", MYID(simpar), 
						i,bp[i].den, bp[i].x, bp[i].y); 
			if(isnan(bp[i].csound)){ 
				DEBUGPRINT("P%d has nan at the sound speed = %d with" 
						"id= %ld: pressure= %g den= %g Delta IE=%g dIE= %g Dt= %g\n", 
						MYID(simpar), i,PINDX(bp+i), bp[i].pressure, bp[i].den, bp[i].ie,bp[i].die,Dtime); 
				exit(9);
			}
		}
		else {
			bp[i].vx = bp[i].vy = 0;
			bp[i].w2= bp[i].rk4.w2backup;
		}
    }
    return Dtime;
}
