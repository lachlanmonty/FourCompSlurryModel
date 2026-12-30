"""Interpret one operating point using GIW's horizontal friction model."""


def interpret(result, index, speed, length, cv, fractions):
    """Return a deposition check and loss explanation for a velocity sweep."""
    limits = [(name, result[key]) for name, key in
              (("heterogeneous", "Vsm_h"), ("stratified", "Vsm_s"))
              if result[key] is not None]
    if limits:
        limit = max(value for _, value in limits)
        component = " and ".join(name for name, value in limits if value == limit)
        difference = speed - limit
        distance = f"{abs(difference):.3f}" if abs(difference) >= .001 else "less than 0.001"
        relation = ("at" if difference == 0 else
                    f"{distance} m/s {'above' if difference > 0 else 'below'}")
        check = (f"At **{speed:.3f} m/s**, the flow is **{relation}** the "
                 f"{component} deposition estimate of **{limit:.3f} m/s**.")
        if difference <= 0:
            return check, (
                "A stationary bed could reduce the open flow area and change the pipe’s "
                "effective roughness. GIW excludes flow below stationary deposition, "
                "so the friction results here may be unreliable."
            )
        check += " This comparison alone cannot rule out a stationary bed."
    elif cv:
        check = ("The solids are all in the two finer size bands. GIW’s heterogeneous "
                 "and stratified deposition estimates do not apply to this split.")
    else:
        check = "At zero solids concentration, the PSD has no effect on friction or deposition."

    total = result["i_m"][index]
    loss = (f"Friction accounts for **{total * 1000:,.2f} m of water head per km**, "
            f"equivalent to **{total * 9.81 * length:,.2f} kPa** over {length:,.2f} m.")
    if not cv:
        return check, loss + " Only liquid friction contributes."

    # GIW slides 4 and 12. The carrier term includes the liquid itself.
    fields = ("i_f", "delta_i_p", "delta_i_h", "delta_i_s")
    contributions = [result[key][index] for key in fields]
    lead = max(range(4), key=contributions.__getitem__)
    share = f"{contributions[lead] / total:.1%}"
    if lead == 0:
        explanation = (f"Carrier friction contributes **{share}** of the loss. "
                       "This includes the liquid and the effect of any fines below 40 µm "
                       "on carrier density and viscosity.")
    else:
        name, mechanism = {
            1: ("Pseudo-homogeneous", "Turbulence supports these grains. They increase "
                "the effective density without adding to carrier viscosity."),
            2: ("Heterogeneous", "The model treats these grains as partly supported "
                "by turbulence and partly by contact with the pipe wall."),
            3: ("Stratified", "The model attributes this contribution to sliding "
                "friction between coarse grains and the pipe wall."),
        }[lead]
        explanation = (f"{name} particles make up **{fractions[lead]:.1%}** of the solids "
                       f"and account for **{share}** of the friction loss. {mechanism}")
    return check, loss + " " + explanation
