"""Port the o2_limits_glucose option to the putidaFoam of the Kestrel workspace.

    python3 port_o2.py <putidaFoam source directory>

The same change as this branch makes to microbeModel.C, createFields.H,
bioReact.H and wellMixed.H, as exact-text edits of that workspace's source
(which differs from this branch's in its pH model, not in the lines edited
here). Stops if a piece of text is not found exactly once.
"""

import sys
from pathlib import Path

d = Path(sys.argv[1])


def replace(name, old, new):
    path = d / name
    text = path.read_text()
    if text.count(old) != 1:
        sys.exit(
            f"{name}: expected one match, found {text.count(old)}:\n{old}"
        )
    path.write_text(text.replace(old, new))
    print("edited", name)


# -------------------------------------------------------- microbeModel.C
replace(
    "microbeModel.C",
    """                          {"cap_n", 9}};""",
    """                          {"cap_n", 9},
                          {"o2_limits_glucose", 10}}; // 1 or 0, ML model only""",
)
replace(
    "microbeModel.C",
    """    std::vector<double> eval_torch_model(const std::vector<double>& inputs)
    {
        if (!model_loaded)""",
    """    // Range of the first input (glucose exchange) that the training range of
    // the ML model holds at a given second input (oxygen exchange): where the
    // line of that oxygen exchange crosses the triangulation. Returns false
    // when it does not cross it.
    bool glucose_range_at(double o2_exchange,
                          const std::vector<std::vector<double>>& points,
                          const std::vector<std::vector<int>>& simplices,
                          double& x_lo,
                          double& x_hi)
    {
        bool found = false;
        for (const auto& simplex : simplices)
        {
            for (int e = 0; e < 3; e++)
            {
                const std::vector<double>& p = points[simplex[e]];
                const std::vector<double>& q = points[simplex[(e + 1) % 3]];
                const double dp = p[1] - o2_exchange;
                const double dq = q[1] - o2_exchange;
                if (dp*dq > 0.0)
                {
                    continue; // both ends on the same side of the line
                }
                // An edge that lies on the line counts with both its ends.
                const bool on_line = (dp == dq);
                const double xa =
                    on_line ? p[0] : p[0] + dp/(dp - dq)*(q[0] - p[0]);
                const double xb = on_line ? q[0] : xa;
                if (!found)
                {
                    x_lo = std::min(xa, xb);
                    x_hi = std::max(xa, xb);
                    found = true;
                }
                else
                {
                    x_lo = std::min(x_lo, std::min(xa, xb));
                    x_hi = std::max(x_hi, std::max(xa, xb));
                }
            }
        }
        return found;
    }

    // Largest glucose uptake, up to q_glucose, that the training range of the
    // ML model holds at the oxygen uptake q_o2 (both mol/(kg*hr), positive
    // for uptake). Returns false when the range holds none.
    bool glucose_uptake_in_range(double q_glucose, double q_o2, double& q_s)
    {
        double x_lo = 0.0;
        double x_hi = 0.0;
        if (!glucose_range_at(-q_o2, tri_points, tri_simplices, x_lo, x_hi))
        {
            return false;
        }
        // The inputs of the model are negative for uptake.
        const double q_top = -x_lo;
        const double q_bottom = -x_hi;
        if (q_glucose < q_bottom)
        {
            return false;
        }
        // Stay just inside the edge, so that round-off cannot put the point
        // outside the range.
        q_s = std::min(q_glucose, q_top - 1e-6*(q_top - q_bottom));
        return true;
    }

    // in_range, when given, reports whether the inputs lie in the training
    // range of the model. Outside it the outputs are zeros.
    std::vector<double> eval_torch_model(const std::vector<double>& inputs,
                                         bool* in_range = nullptr)
    {
        if (in_range)
        {
            *in_range = false;
        }
        if (!model_loaded)""",
)
replace(
    "microbeModel.C",
    """        if (is_point_in_convex_hull(inputs, tri_points, tri_simplices))
        {
            std::vector<double> scaled_input = scale_input(inputs, x_mean, x_scale);""",
    """        if (is_point_in_convex_hull(inputs, tri_points, tri_simplices))
        {
            if (in_range)
            {
                *in_range = true;
            }
            std::vector<double> scaled_input = scale_input(inputs, x_mean, x_scale);""",
)
replace(
    "microbeModel.C",
    """        double rglu = -q_s*solnvec[X]; // mol / (m^3 * hr)
        double our = y_os * q_s * solnvec[X];

        // Prepare input for the model
        std::vector<double> inputs = {rglu / solnvec[X], -our / solnvec[X]}; // mol/(kg*hr)
        // Evaluate model
        std::vector<double> outputs = eval_torch_model(inputs);
        // Extract the outputs""",
    """        double rglu = -q_s*solnvec[X]; // mol / (m^3 * hr)
        // Oxygen uptake. It carries the oxygen factor F_e whichever way the
        // glucose uptake is coupled to oxygen below (see get_our).
        double our = y_os * q_s * solnvec[X];

        // Prepare input for the model
        std::vector<double> inputs = {rglu / solnvec[X], -our / solnvec[X]}; // mol/(kg*hr)
        // Evaluate model
        std::vector<double> outputs;
        if (MM_params[MM_param_keys["o2_limits_glucose"]] != 0.0)
        {
            // Low oxygen slows glucose and oxygen uptake alike: the model is
            // always asked for y_os oxygen per glucose.
            outputs = eval_torch_model(inputs);
        }
        else
        {
            // Low oxygen slows the oxygen uptake only. Glucose is taken up
            // as fast as glucose allows, so the model is asked for less
            // oxygen per glucose where oxygen is short. Where that leaves
            // the training range of the model, the glucose uptake is cut
            // back to the edge of the range. Where the range holds no
            // glucose uptake at all for this oxygen uptake, the coupling
            // above applies and the outputs are zeros, as they are there.
            const double q_free = q_max*F_s;
            double q_new = q_s;
            bool in_range = false;
            inputs[0] = -q_free;
            outputs = eval_torch_model(inputs, &in_range);
            if (in_range)
            {
                q_new = q_free;
            }
            else if (glucose_uptake_in_range(q_free, -inputs[1], q_new))
            {
                inputs[0] = -q_new;
                outputs = eval_torch_model(inputs);
            }
            rglu = -q_new*solnvec[X];
        }
        // Extract the outputs""",
)

# -------------------------------------------------------- createFields.H
replace(
    "createFields.H",
    """reaction_props.readIfPresent("cap_n", cap_n);
""",
    """reaction_props.readIfPresent("cap_n", cap_n);
// Whether low oxygen slows the glucose uptake of the ML model. Optional, a
// switch: "o2_limits_glucose false;". Without the entry (or with true) the
// glucose uptake carries the oxygen factor O2/(O2 + K_o), like the oxygen
// uptake, as before the entry existed. With false only the oxygen uptake
// carries it: glucose is taken up as fast as glucose allows, so the ML model
// is asked for less oxygen per glucose where oxygen is short, and where that
// leaves its training range the glucose uptake is cut back to the edge of
// the range. The oxygen uptake, and with it the oxygen sink, is the same
// either way. The MM model has fixed yields and does not take the entry.
Switch o2_limits_glucose(true);
reaction_props.readIfPresent("o2_limits_glucose", o2_limits_glucose);
if (!bool(o2_limits_glucose) && !bool(use_ml))
{
    FatalErrorInFunction
        << "o2_limits_glucose false needs use_ml true" << nl
        << exit(FatalError);
}
""",
)

# ----------------------------------------------- bioReact.H, wellMixed.H
SET_OPTION = """    MM_params[microbemodel::MM_param_keys["cap_n"]] = cap_n;
    MM_params[microbemodel::MM_param_keys["o2_limits_glucose"]] =
        bool(o2_limits_glucose) ? 1.0 : 0.0;
"""
replace(
    "bioReact.H",
    "    std::vector<double> MM_params(10); // 10 parameters for the Monod "
    "Michaelis Menten kinetics",
    "    std::vector<double> MM_params(11); // parameters of the Monod "
    "Michaelis Menten kinetics",
)
replace(
    "bioReact.H",
    """    MM_params[microbemodel::MM_param_keys["cap_n"]] = cap_n;
""",
    SET_OPTION,
)
replace(
    "wellMixed.H",
    "    std::vector<double> MM_params(10);",
    "    std::vector<double> MM_params(11);",
)
replace(
    "wellMixed.H",
    """    MM_params[microbemodel::MM_param_keys["cap_n"]] = cap_n;
""",
    SET_OPTION,
)
