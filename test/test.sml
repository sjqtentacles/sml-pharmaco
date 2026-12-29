structure Tests =
struct
  open Harness
  (* relative error; the expected value must be non-zero *)
  fun closeRel name (e, a, eps) = check name (Real.abs ((a - e) / e) <= eps)
  fun close name (e, a, eps) = check name (Real.abs (e - a) <= eps)

  fun run () =
  let
    val () = section "half-life"
    val () = close "half-life ke=ln2" (1.0, Pharmaco.halfLife (Math.ln 2.0), 1e~12)

    val () = section "one-compartment IV"
    val ke = Math.ln 2.0
    val c = Pharmaco.oneCompartmentIV {dose=100.0, vd=10.0, ke=ke}
    val () = close "C0 at t=0" (10.0, c 0.0, 1e~9)
    val () = close "C at t=t1/2" (5.0, c (Pharmaco.halfLife ke), 1e~9)
    val () = close "C at 2*t1/2" (2.5, c (2.0 * Pharmaco.halfLife ke), 1e~9)

    val () = section "clearance"
    val () = close "CL = ke*Vd" (10.0, Pharmaco.clearance {ke=1.0, vd=10.0}, 1e~12)

    val () = section "Vd from dose and C0"
    val () = close "Vd = dose/C0" (10.0, Pharmaco.vdFromDoseC0 {dose=100.0, c0=10.0}, 1e~12)

    val () = section "steady-state accumulation"
    val tHalf = Pharmaco.halfLife ke
    val () = close "SS accum tau=t1/2 = 2" (2.0,
               Pharmaco.steadyStateAccumulation {ke=ke, tau=tHalf}, 1e~9)

    (* 1/(1 - exp(~x)) = 1/x + 1/2 + x/12 - ... for small x *)
    val () = closeRel "SS accum ke*tau = 1e-10" (1.0e10 + 0.5,
               Pharmaco.steadyStateAccumulation {ke=1.0e~10, tau=1.0}, 1e~14)
    val () = closeRel "SS accum ke*tau = 1e-17 is finite" (1.0e17,
               Pharmaco.steadyStateAccumulation {ke=1.0e~17, tau=1.0}, 1e~14)
    fun accumSeries x = 1.0 / x + 0.5 + x / 12.0
    val () = closeRel "SS accum just below the series switch" (accumSeries 0.999e~3,
               Pharmaco.steadyStateAccumulation {ke=0.999e~3, tau=1.0}, 1e~12)
    val () = closeRel "SS accum just above the series switch" (accumSeries 1.001e~3,
               Pharmaco.steadyStateAccumulation {ke=1.001e~3, tau=1.0}, 1e~12)

    val () = section "AUC trapezoid"
    val pts = [(0.0, 5.0), (1.0, 5.0), (2.0, 5.0)]
    val () = close "AUC constant" (10.0, Pharmaco.aucTrapezoid pts, 1e~12)
    val pts2 = [(0.0, 0.0), (1.0, 1.0), (2.0, 2.0)]
    val () = close "AUC linear ramp" (2.0, Pharmaco.aucTrapezoid pts2, 1e~12)
    val () = close "AUC single pt" (0.0, Pharmaco.aucTrapezoid [(0.0, 5.0)], 1e~12)
    val () = close "AUC empty" (0.0, Pharmaco.aucTrapezoid [], 1e~12)

    val () = section "oral one-compartment"
    val c2 = Pharmaco.oneCompartmentOral {dose=100.0, vd=10.0, ka=2.0, ke=0.5, f=1.0}
    val () = close "oral C at t=0" (0.0, c2 0.0, 1e~9)
    val () = check "oral C > 0 at t=1" (c2 1.0 > 0.0)

    (* the textbook Bateman form, for well separated rates *)
    fun bateman (ka, ke, t) =
      10.0 * ka / (ka - ke) * (Math.exp (~ke * t) - Math.exp (~ka * t))
    fun oral (ka, ke) = Pharmaco.oneCompartmentOral {dose=100.0, vd=10.0, ka=ka, ke=ke, f=1.0}
    val () = closeRel "oral C, ka > ke" (bateman (2.0, 0.5, 3.0), oral (2.0, 0.5) 3.0, 1e~13)
    val () = closeRel "oral C, flip-flop ka < ke" (bateman (0.5, 2.0, 3.0), oral (0.5, 2.0) 3.0, 1e~13)

    val () = section "oral one-compartment, ka close to ke"
    (* with ke = 1, t = 1, ka = 1 + d: C = 10 e^-1 (1 + d/2 + O(d^2)) *)
    fun near (label, d) =
      let val ka = 1.0 + d
          val d = ka - 1.0      (* the difference actually represented *)
      in closeRel ("ka - ke = " ^ label)
           (10.0 * Math.exp ~1.0 * (1.0 + d / 2.0), oral (ka, 1.0) 1.0, 1e~12)
      end
    val () = near ("0", 0.0)
    val () = near ("5e-11", 5.0e~11)
    val () = near ("2e-10", 2.0e~10)
    val () = near ("-2e-10", ~2.0e~10)
    val () = near ("1e-6", 1.0e~6)

    val () = section "two-compartment IV"
    val c3 = Pharmaco.twoCompartmentIV {a=8.0, alpha=1.5, b=2.0, beta=0.2}
    val () = close "2-comp C0" (10.0, c3 0.0, 1e~9)
    val () = check "2-comp C decreases" (c3 1.0 < c3 0.0)

  in Harness.run () end
end
