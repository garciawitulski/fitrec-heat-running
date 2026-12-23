* Start times around the changes to and from daylight saving time.
*
* Runs within a window around each change in the time zone of the run (from `before' days before to `before' - 1 days after). A
* run in two windows belongs to the most recent past change, or to the nearer one if both lie ahead. The start time is regressed
* on the jumps after forward and backward changes, with separate linear trends before and after each type of change, the bins
* of the daily maximum, daily precipitation, weekday indicators and runner x zone x change effects.
* Share followed = (jump after a forward change - jump after a backward change)/120 minutes.

use "$HEAT_WORK/runs.dta", clear
keep session_id runner day gps_iana_zone start_minutes_local a3_precip_mm modelled $HEAT_BINS $HEAT_DOW
tempfile runs
quietly save `runs'

* dates of the change, and the zones that never change with dates lent by America/Denver or Europe/Berlin
use "$HEAT_PANELS/clock_changes.dta", clear
capture confirm string variable change
if !_rc {
    rename change text
    quietly generate long change = daily(text, "YMD")
    drop text
}
format change %td
keep gps_iana_zone change forward
tempfile real lent zones
quietly save `real'
keep gps_iana_zone
quietly duplicates drop
quietly save `zones'
use gps_iana_zone using `runs', clear
quietly duplicates drop
quietly merge 1:1 gps_iana_zone using `zones', keep(master) nogenerate
rename gps_iana_zone zone
quietly generate str40 gps_iana_zone = cond(substr(zone, 1, 8) == "America/", "America/Denver", "Europe/Berlin")
quietly joinby gps_iana_zone using `real'
drop gps_iana_zone
rename zone gps_iana_zone
quietly save `lent'

* clock_sample changes before shift: the runs around the changes, moved by `shift' days for a placebo
capture program drop clock_sample
program define clock_sample
    args changes before shift runs real
    use "`changes'", clear
    quietly {
        replace change = change + `shift'
        if `shift' != 0 {
            * a placebo window contains no true change of the same zone
            preserve
            rename change fake
            drop forward
            joinby gps_iana_zone using "`real'"
            keep if abs(change - fake) <= `before'
            keep gps_iana_zone fake
            duplicates drop
            rename fake change
            tempfile clash
            generate byte clash = 1
            save `clash'
            restore
            merge m:1 gps_iana_zone change using `clash', keep(master match) nogenerate
        }
        else generate byte clash = .
        expand 2*`before'
        bysort gps_iana_zone change forward: generate int days_from = _n - `before' - 1
        generate long day = change + days_from
        generate byte future = days_from < 0
        generate int distance = abs(days_from)
        bysort gps_iana_zone day (future distance): keep if _n == 1
        merge 1:m gps_iana_zone day using "`runs'", keep(match) nogenerate
        keep if modelled & clash != 1
    }
end

local shift_placebo_minus56 -56
local shift_placebo_plus56 56
local shift_placebo_plus56_noholiday 56
foreach v in window_14 window_21 window_28 balanced_21 donut_21 placebo_minus56 placebo_plus56 placebo_plus56_noholiday ///
    placebo_nodst_zones {
    local before = cond("`v'" == "window_14", 14, cond("`v'" == "window_28", 28, 21))
    local shift = cond("`shift_`v''" == "", 0, real("`shift_`v''"))
    local changes = cond("`v'" == "placebo_nodst_zones", "`lent'", "`real'")
    clock_sample "`changes'" `before' `shift' "`runs'" "`real'"
    quietly {
        generate byte after = days_from >= 0
        egen long group = group(runner gps_iana_zone change)
        if "`v'" == "balanced_21" {
            bysort group: egen byte low = min(after)
            by group: egen byte high = max(after)
            keep if low == 0 & high == 1
        }
        if "`v'" == "donut_21" keep if days_from < -3 | days_from > 2
        if "`v'" == "placebo_plus56_noholiday" {
            drop if (month(day) == 12 & day(day) >= 20) | (month(day) == 1 & day(day) <= 6)
        }
        generate byte forward_jump   = after*forward
        generate byte back_jump      = after*(1 - forward)
        generate int  forward_before = days_from*forward*(1 - after)
        generate int  forward_after  = days_from*forward*after
        generate int  back_before    = days_from*(1 - forward)*(1 - after)
        generate int  back_after     = days_from*(1 - forward)*after
    }
    sort runner day session_id
    heat_fit start_minutes_local, x(forward_jump back_jump) fe(group) ///
        z(forward_before forward_after back_before back_after $HEAT_BINS $HEAT_DOW a3_precip_mm)
    heat_lc clock/`v'/jump_forward, terms("start_minutes_local:forward_jump 1")
    heat_lc clock/`v'/jump_back, terms("start_minutes_local:back_jump 1")
    heat_lc clock/`v'/share_followed, terms("start_minutes_local:forward_jump 1 start_minutes_local:back_jump -1") ///
        scale(`=1/120')
    quietly egen byte zone = tag(gps_iana_zone)
    quietly egen byte switch = tag(gps_iana_zone change)
    foreach k in zone switch {
        quietly count if `k'
        local plural = cond("`k'" == "zone", "zones", "switches")
        heat_add clock/`v'/`plural', est(r(N))
    }
}
heat_save clock_changes
