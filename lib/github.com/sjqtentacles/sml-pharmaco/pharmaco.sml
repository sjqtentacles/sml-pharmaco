structure Pharmaco :> PHARMACO =
struct
  (* |x| below which 1 - exp(~x) is taken from its Taylor series, because the
     direct subtraction cancels. *)
  val smallX = 1e~3

  (* (1 - exp(~x)) / x for |x| < smallX; the next term is below 2e~18. *)
  fun phi x =
    1.0 - x * (0.5 - x * (1.0 / 6.0 - x * (1.0 / 24.0 - x / 120.0)))

  fun oneCompartmentIV {dose, vd, ke} t =
    (dose / vd) * Math.exp (~ke * t)

  fun oneCompartmentOral {dose, vd, ka, ke, f} t =
    let
      (* The Bateman equation is symmetric in ka and ke; factor out the slower
         exponential so that nothing cancels as ka approaches ke:
           (exp(~ke t) - exp(~ka t)) / (ka - ke)
             = exp(~m t) * (1 - exp(~d t)) / d,  m = min, d = |ka - ke| *)
      val m = Real.min (ka, ke)
      val d = Real.abs (ka - ke)
      val x = d * t
      val g = if Real.abs x < smallX then t * phi x
              else (1.0 - Math.exp (~x)) / d
    in
      (dose * f * ka / vd) * Math.exp (~m * t) * g
    end

  fun twoCompartmentIV {a, alpha, b, beta} t =
    a * Math.exp (~alpha * t) + b * Math.exp (~beta * t)

  fun halfLife ke = Math.ln 2.0 / ke

  fun clearance {ke, vd} : real = ke * vd

  fun vdFromDoseC0 {dose, c0} = dose / c0

  fun steadyStateAccumulation {ke, tau} =
    let val x = ke * tau
    in
      if Real.abs x < smallX then 1.0 / (x * phi x)
      else 1.0 / (1.0 - Math.exp (~x))
    end

  fun aucTrapezoid pts =
    let
      fun go [] acc = acc
        | go [_] acc = acc
        | go ((t0, c0) :: (rest as (t1, c1) :: _)) acc =
            go rest (acc + (c0 + c1) * (t1 - t0) / 2.0)
    in go pts 0.0 end
end
