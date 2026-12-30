###########################################################################################
# UndidMakieExt.jl: drawing the plots of an UndidResult with Makie                        #
#                                                                                         #
# This extension is loaded when Makie is (through a backend such as CairoMakie). What a   #
# plot shows is decided in src/plots.jl (plot_layout); here it is only drawn.             #
###########################################################################################

module UndidMakieExt

using Makie
using Undid
using Undid: PlotLayout, UndidResult, plot_layout

# Colours of the treated silos, in a fixed order (with more silos than colours, they are used again with another line style), of the control
# silos and their average, of the event study, and of text, axes and grid. They are those of DiDInt.jl.
const SERIES_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948",
                       "#8c5a2b", "#12a5c9", "#9a9c00", "#a23b8f", "#0d366b", "#7ac74f", "#7b1f1f", "#00695c"]
const SERIES_LINESTYLES = [:solid, :dash, :dashdot]
const CONTROL_COLOR, CONTROL_AVERAGE_COLOR, ESTIMATE_COLOR, INTERVAL_COLOR = "#b9b8b0", "#52514e", "#1f1f1d", "#87ceeb"
const TREATMENT_LINE = (color = "#1f1f1d", linestyle = :dash, linewidth = 1.3)
const TEXT_COLOR, AXIS_COLOR, GRID_COLOR = "#52514e", "#898781", "#e6e5df"

undid_theme() = Makie.Theme(fontsize = 13, Legend = (framevisible = false, labelsize = 12, patchsize = (26, 14)),
    Axis = (backgroundcolor = :white, xgridcolor = GRID_COLOR, ygridcolor = GRID_COLOR, xtickcolor = AXIS_COLOR, ytickcolor = AXIS_COLOR,
            topspinecolor = AXIS_COLOR, bottomspinecolor = AXIS_COLOR, leftspinecolor = AXIS_COLOR, rightspinecolor = AXIS_COLOR,
            xticklabelcolor = TEXT_COLOR, yticklabelcolor = TEXT_COLOR, xticklabelsize = 12, yticklabelsize = 12, titlesize = 12))

"""
    plot(result::UndidResult; plot_type = "conditional", treated_silos = nothing, controls = "average", weights = nothing,
         event_window = nothing, ci = 0.95, groupmin = 3, size = nothing, title = nothing)

Draw a plot of the silos' mean outcomes, as a Makie `Figure`. The arguments are described under [`UndidResult`](@ref).
"""
function Makie.plot(result::UndidResult; size::Union{Tuple{<:Real, <:Real}, Nothing} = nothing, options...)
    layout = plot_layout(result; options...)
    return Makie.with_theme(() -> draw_layout(layout, size), undid_theme())
end

function line_style(role, color)

    # The colour, line style and width of a line
    role == :control && return (color = CONTROL_COLOR, linestyle = :solid, linewidth = 1.2)
    role == :average && return (color = CONTROL_AVERAGE_COLOR, linestyle = :solid, linewidth = 2)
    role == :estimate && return (color = ESTIMATE_COLOR, linestyle = :solid, linewidth = 2)
    style = SERIES_LINESTYLES[mod1(cld(color, length(SERIES_COLORS)), length(SERIES_LINESTYLES))]
    return (color = SERIES_COLORS[mod1(color, length(SERIES_COLORS))], linestyle = style, linewidth = 2)
end

function draw_layout(layout::PlotLayout, size)

    # A title, a grid of panels that share their axes, the axis labels, and a legend below the panels
    n_panels = length(layout.panels)
    ncols = n_panels <= 3 ? n_panels : ceil(Int, sqrt(n_panels))
    nrows = cld(n_panels, ncols)
    elements, labels = legend_contents(layout)
    width = isnothing(size) ? max(800, 290 * ncols) : size[1]
    legend_columns = clamp(floor(Int, (width - 60) / (50 + 7 * maximum(length, labels))), 1, length(labels))
    legend_rows = cld(length(labels), legend_columns)
    size = something(size, (width, (n_panels == 1 ? 420 : 100 + 220 * nrows) + 20 * legend_rows))

    figure = Makie.Figure(; size = size)
    Makie.Label(figure[1, 2], layout.title; font = :bold, tellwidth = false,
                fontsize = min(16, (width - 60) / (0.6 * max(length(layout.title), 1))))
    Makie.Label(figure[2, 1], layout.ylabel; rotation = pi / 2, tellheight = false)
    Makie.Label(figure[3, 2], layout.xlabel; tellwidth = false)
    panels = figure[2, 2] = Makie.GridLayout()
    axes = map(1:n_panels) do panel
        row, column = fldmod1(panel, ncols)
        axis = Makie.Axis(panels[row, column]; title = layout.panels[panel], xticks = axis_ticks(layout, (width - 80) / ncols))
        draw_panel!(axis, layout, panel)
        column == 1 || Makie.hideydecorations!(axis; grid = false, ticks = false)
        panel + ncols <= n_panels && Makie.hidexdecorations!(axis; grid = false, ticks = false)
        axis
    end
    Makie.linkaxes!(axes...)
    Makie.Legend(figure[4, 2], elements, labels; orientation = :horizontal, nbanks = legend_rows, tellwidth = false, tellheight = true)
    return figure
end

function draw_panel!(axis, layout, panel)

    # The lines of a panel, the control silos first
    Makie.vlines!(axis, layout.treatment[panel]; TREATMENT_LINE...)
    own = layout.lines[layout.lines.panel .== panel, :]
    markers = maximum(layout.lines.x) - minimum(layout.lines.x) < 30
    for name in unique(own.line)
        rows = own[own.line .== name, :]
        style = line_style(rows.role[1], rows.color[1])
        drawn = .!isnan.(rows.lower)
        if any(drawn)
            Makie.rangebars!(axis, rows.x[drawn], rows.lower[drawn], rows.upper[drawn]; color = INTERVAL_COLOR, linewidth = 2, whiskerwidth = 8)
        end
        Makie.lines!(axis, rows.x, rows.y; style...)
        markers && Makie.scatter!(axis, rows.x, rows.y; color = style.color, markersize = rows.role[1] == :control ? 5 : 7)
    end
end

function legend_contents(layout)

    # One entry per label: the silos, the treated ones in the order of their colours, and then the other marks
    order = Dict(:control => length(layout.panels) == 1 ? 0 : 3, :treated => 1, :estimate => 1, :average => 2)
    entries = unique(layout.lines[!, [:label, :role, :color]])
    entries = entries[sortperm([(order[row.role], row.color) for row in eachrow(entries)]), :]
    elements = Any[Makie.LineElement(; line_style(row.role, row.color)...) for row in eachrow(entries)]
    labels = copy(entries.label)
    if layout.interval_label != ""
        push!(elements, Makie.LineElement(color = INTERVAL_COLOR, linewidth = 3))
        push!(labels, layout.interval_label)
    end
    push!(elements, Makie.LineElement(; TREATMENT_LINE...))
    push!(labels, "First treated period")
    return elements, labels
end

function axis_ticks(layout, panel_width)

    # As many dates, or whole numbers of periods since treatment, as fit in a panel of this width
    if !isnothing(layout.dates)
        step = cld(length(layout.dates), max(2, floor(Int, panel_width / (8 * (maximum(length, layout.dates) + 2)))))
        keep = 1:step:length(layout.dates)
        return (collect(keep), layout.dates[keep])
    end
    first_x, last_x = extrema(layout.lines.x)
    step = cld(last_x - first_x + 1, max(2, floor(Int, panel_width / 40)))
    return collect(cld(first_x, step) * step:step:last_x)
end

end
