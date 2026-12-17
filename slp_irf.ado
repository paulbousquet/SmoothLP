*! slp_irf 1.4.0 15dec2026
program slp_irf, eclass
    version 15.0
    syntax anything(equalok) [if] [in], [LAMbda(numlist) H(integer 20) K(integer 5) H1(integer 0) R(integer 2) Lag(integer 0) NWLag(integer 0) bdeg(integer 3) vmat(string) irfscale(real 1) usmooth(real .01) ztail(real .05) TITle(string asis) GRAPHName(name) RESULTSPrefix(name) CIPrefix(name) MULT CUM NODRAW NOADJ RECursive]

    if `"`title'"' != "" & !inlist(substr(`"`title'"', 1, 1), char(34), char(96)) {
        local title `"`"`title'"'"'
    }

    // The response and band are saved as result1, irc1 and irc2 (or under the prefixes
    // given), with the horizon in time
    if "`resultsprefix'" == "" local resultsprefix result
    if "`ciprefix'" == "" local ciprefix irc

    // Leads F#.y are built with time-series operators. Without tsset (allowed only when
    // lag() is not used), the observations are taken as consecutive periods in their
    // current order.
    local tsok 1
    capture quietly tsset
    if _rc {
        if `lag' > 0 {
            di as error "data must be tsset with lag option"
            exit 459
        }
        local tsok 0
    }
    else {
        local tvar `r(timevar)'
        local tdelta = r(tdelta)
        local pvar `r(panelvar)'
        if "`pvar'" != "" {
            di as text "warning: data are xtset by `pvar'; slp_irf treats them as one time series:"
            di as text "cross-validation folds and standard errors ignore the panels"
        }
    }

    // Input validation
    if `h' <= 0 {
        di as error "h() must be a positive integer"
        exit 198
    }
    if `h1' < 0 {
        di as error "h1() must be non-negative"
        exit 198
    }
    // With h1() > 0, the contemporaneous outcome is a control, as with recursive
    if "`recursive'" != "" & `h1' == 0 local h1 = 1
    if `h1' > 0 local recursive recursive
    if `h1' >= `h' {
        di as error "h() must be greater than h1()"
        exit 198
    }
    if `bdeg' < 1 {
        di as error "bdeg() must be a positive integer"
        exit 198
    }
    if `r' < 0 | `r' > `h' - `h1' + `bdeg' - 2 {
        di as error "r() must be between 0 and h() - h1() + bdeg() - 2"
        exit 198
    }
    if `ztail' <= 0 | `ztail' >= .5 {
        di as error "ztail() must be strictly between 0 and .5"
        exit 198
    }
    if `irfscale' == 0 | missing(`irfscale') {
        di as error "irfscale() must be a nonzero number"
        exit 198
    }
    if `k' <= 1 {
        di as error "k() must be greater than 1 for cross-validation"
        exit 198
    }
	if `usmooth' < 0 {
        di as error "usmooth() must be non-negative"
        exit 198
    }
    if `lag' < 0 | `nwlag' < 0 {
        di as error "lag() and nwlag() must be non-negative"
        exit 198
    }

    // Restrict to the if/in sample before leads, lags and factor terms are built, so the
    // estimates match running the command after -keep if-. Everything below works on a copy;
    // the user's data are restored before any results are written back.
    unab origvars : _all
    marksample touse, novarlist
    tempvar obsid
    quietly gen long `obsid' = _n
    preserve
    quietly keep if `touse'
    if _N == 0 {
        di as error "no observations"
        exit 2000
    }
    if !`tsok' {
        tempvar period
        quietly gen long `period' = _n
        quietly tsset `period'
    }
    // Newey-West lags count periods of the time variable, as the leads do, so a period
    // with no observation is a gap. With panel data they count observations.
    tempvar hdate
    if !`tsok' quietly gen double `hdate' = `period'
    else if "`pvar'" != "" quietly gen double `hdate' = `obsid'
    else {
        quietly summarize `tvar', meanonly
        quietly gen double `hdate' = round((`tvar' - r(min)) / `tdelta')
    }

    // Parse input. _slp_parse splits the specification into the response, the shock or the
    // IV group, and the controls, keeping operator parentheses such as L(0/1).rr intact.
    // Factor-variable and time-series terms are expanded with fvexpand (base and
    // omitted levels dropped) and created one term at a time with fvrevar, so a subset of
    // levels such as 2.q 3.q 4.q is not given a new base level.
    _slp_parse `anything'
    local y_spec `s(y)'
    local x `s(x)'
    local contr `s(controls)'
    local endg `s(endog)'
    local exg `s(inst)'
    local ivdum = `s(iv)'
    _slp_terms `y_spec'
    local y_terms `r(terms)'
    if wordcount("`y_terms'") != 1 {
        di as error "dependent variable `y_spec' must be a single term; it expands to: `y_terms'"
        exit 198
    }
    fvrevar `y_terms'
    local y `r(varlist)'

	local nlag = `h'
    local x_spec `x'
    _slp_terms `contr'
    local fvt `r(terms)'
    local contr
    foreach fvv of local fvt {
        fvrevar `fvv'
        local contr `contr' `r(varlist)'
    }

    if (`ivdum' > 0) {
        _slp_terms `endg'
        local endg_names `r(terms)'
        local fvt `endg_names'
        local endg
        foreach fvv of local fvt {
            fvrevar `fvv'
            local endg `endg' `r(varlist)'
        }
        if "`exg'" != "" {
            _slp_terms `exg'
            local fvt `r(terms)'
            local exg
            foreach fvv of local fvt {
                fvrevar `fvv'
                local exg `exg' `r(varlist)'
            }
        }
        local EV = wordcount("`endg'")
        if `EV' < 1 {
            di as error "no endogenous variable specified"
            exit 481
        }
        if wordcount("`exg'") < `EV' {
            di as error "each endogenous regressor requires an excluded instrument"
            exit 481
        }
        local varlist `contr' `endg' `exg' `y'
    }
    else {
        _slp_terms `x'
        local x_terms `r(terms)'
        if wordcount("`x_terms'") != 1 {
            di as error "shock variable `x_spec' must be a single term; it expands to: `x_terms'"
            exit 198
        }
        fvrevar `x_terms'
        local x `r(varlist)'
        local varlist `contr' `x' `y'
        local EV = 1
    }

    // Variables written back to the data: the response, the band, the horizon, and with
    // lag(), the lags of each variable of the specification (as var_1, var_2, ...). A
    // variable of that name is replaced only if an earlier run of slp_irf created it.
    local outvars `resultsprefix'1 `ciprefix'1 `ciprefix'2 time
    local lagsrc
    local lagout
    if (`lag' > 0) {
        local lagsrc : list uniq varlist
        local lagsrc : list lagsrc & origvars
        foreach v of local lagsrc {
            forvalues i = 1/`lag' {
                capture confirm name `v'_`i'
                if !_rc local lagout `lagout' `v'_`i'
            }
        }
    }
    foreach v in `outvars' `lagout' {
        capture confirm variable `v', exact
        if !_rc {
            local own : char `v'[slp_irf]
            if "`own'" == "" {
                di as error "variable `v' already defined"
                exit 110
            }
        }
    }

    if ("`recursive'" != "") {
    	local contr `contr' `y'
    }
	
	if (`nwlag'>0){
		local nlag = `nwlag'
		
	}
	
    local w `contr'

    if "`lambda'" == "" {
		local lambda = 0
	}
    
    if (`lag' > 0) {
        local lag_num = 0
    	foreach var of local varlist {
		forv i = 1/`lag' {
		local lag_num = `lag_num' + 1
		tempvar lag_`lag_num'
		quietly gen double `lag_`lag_num'' = L`i'.`var'
		local w `w' `lag_`lag_num''
		}
	}
    }
    	
    tempname dlt b V results irc se minl minrss
	
    if (`ivdum' > 0) {

    // First stage: the fitted values of the endogenous variables are the shocks
		forvalues i=1/`EV' {
			local yy : word `i' of `endg'
			quietly reg `yy' `exg' `w'
			tempvar yy_hat_`i'
			quietly predict double `yy_hat_`i''
			local x `x' `yy_hat_`i'' 
			// First-stage sample, residuals and inverse cross-product, for the variance
			tempvar inB_`i' vh_`i'
			tempname HZ_`i'
			quietly gen byte `inB_`i'' = e(sample)
			quietly predict double `vh_`i'' if `inB_`i'', residuals
			quietly replace `vh_`i'' = 0 if !`inB_`i''
			quietly matrix accum `HZ_`i'' = `exg' `w' if `inB_`i''
			matrix `HZ_`i'' = syminv(`HZ_`i'')
			local inBs `inBs' `inB_`i''
			local vhs `vhs' `vh_`i''
			local hzs `hzs' `HZ_`i''
		}
		local zvs `exg' `w'
    }
		 
    // Check for sufficient observations
    quietly count if !missing(`y')
    if r(N) <= `h' {
        di as error "insufficient observations: need at least `=`h'+1' non-missing observations"
        exit 2001
    }
    
    // Build leads first: a date with a missing shock or control can still be another date's lead
    if ("`cum'" != "") {
    	local yvars
        tempvar cumulative
        quietly generate double `cumulative' = 0
        forvalues i = 0/`h' {
            quietly replace `cumulative' = `cumulative' + F`i'.`y'
            if `i' >= `h1' {
                tempvar ytemp_`i'
                quietly generate double `ytemp_`i'' = `cumulative'
                local yvars `yvars' `ytemp_`i''
            }
        }
	}
    else {
    	local yvars
    	forvalues i=`h1'/`h' {
		tempvar ytemp_`i'
		local yvars `yvars' `ytemp_`i''
		quietly gen double `ytemp_`i'' = F`i'.`y'
	}
    	
    }
    
    local shabang `x' `w' 
     
    foreach var of local shabang {
    	quietly drop if missing(`var')
    }

    // Drop controls that are collinear with the constant or with each other, as regress
    // would (for example, lags of seasonal dummies)
    if "`w'" != "" {
        local nw0 : word count `w'
        quietly _rmcoll `w', forcedrop
        local w `r(varlist)'
        local nw1 : word count `w'
        if `nw1' < `nw0' di as txt "note: `=`nw0'-`nw1'' control(s) omitted because of collinearity"
    }
	

    // Shock size: residual SD of the shock given the controls. Under IV, each response
    // uses the residual SD of its own endogenous variable.
    if (`ivdum' > 0) local svars `endg'
    else local svars `x'
    matrix `dlt' = J(1, `EV', `irfscale')
    if ("`noadj'" == "") {
        forvalues i = 1/`EV' {
            local s : word `i' of `svars'
            if ("`w'" != "") {
                quietly reg `s' `w'
                matrix `dlt'[1, `i'] = e(rmse) * `irfscale'
            }
            else {
                quietly sum `s'
                matrix `dlt'[1, `i'] = r(sd) * `irfscale'
            }
        }
    }
	
    // Dates with no outcome at any horizon add no rows: drop them so they do not count in
    // e(N) or the cross-validation folds. The shock's standard deviation above still uses
    // every date on which the shock and controls are observed.
    tempvar ny
    quietly egen `ny' = rownonmiss(`yvars')
    // Under IV, first-stage dates without an outcome still move the first-stage estimates,
    // so their first-stage data are kept for the variance
    tempname xtra
    if (`ivdum' > 0) {
        tempvar xsel
        quietly gen byte `xsel' = 0
        foreach v of local inBs {
            quietly replace `xsel' = 1 if `v' & `ny' == 0
        }
        mata: `xtra' = st_data(., "`obsid' `zvs' `vhs' `inBs' `hdate'", "`xsel'")
    }
    else {
        mata: `xtra' = J(0, 0, .)
    }
    quietly drop if `ny' == 0
    local T = _N

    // All estimation is done in Mata on the data in memory; only the outputs come back,
    // into temporary matrices and scalars
    tempname ids hds
    mata: `ids' = st_data(., "`obsid'")
    mata: `hds' = st_data(., "`hdate'")
    mata: _slp_main("`yvars'", "`x'", "`w'", "`endg'", `bdeg', `ivdum', `h1', `h', `r', `EV', `k', ///
        st_matrix("`dlt'"), `nlag', `ztail', "`lambda'", "`vmat'", `usmooth', ///
        "`results' `irc' `se' `b' `V' `minl' `minrss'", ///
        "`zvs'", "`vhs'", "`inBs'", "`hzs'", `ids', `xtra', `hds')
    mata: mata drop `xtra' `hds'

    restore

    tempvar esamp
    quietly gen byte `esamp' = 0
    mata: st_store(`ids', "`esamp'", J(rows(`ids'), 1, 1))
    mata: mata drop `ids'

    // Column names: one per horizon, with an equation per shock when there are several endogenous variables
    local cn
    if (`EV' > 1) {
        forvalues i = 1/`EV' {
            local eq : word `i' of `endg_names'
            local eq = strtoname("`eq'")
            forvalues j = `h1'/`h' {
                local cn `cn' `eq':h`j'
            }
        }
    }
    else {
        forvalues j = `h1'/`h' {
            local cn `cn' h`j'
        }
    }
    matrix colnames `b' = `cn'
    matrix colnames `V' = `cn'
    matrix rownames `V' = `cn'
    tempname bd Vd
    matrix `bd' = `b'
    matrix `Vd' = `V'

    // Response and band by horizon, one row per horizon starting in the first observation
    // (with several endogenous variables, one block of h()+1 rows per variable)
    tempvar gb glo ghi
    local nr = min(rowsof(`results'), _N)
    quietly gen double `gb' = .
    quietly gen double `glo' = .
    quietly gen double `ghi' = .
    mata: st_store((1::`nr'), ("`gb'", "`glo'", "`ghi'"), (st_matrix("`results'"), st_matrix("`irc'"))[|1,1 \ `nr',3|])
    foreach v in `outvars' `lagout' {
        capture confirm variable `v', exact
        if !_rc drop `v'
    }
    quietly gen double `resultsprefix'1 = `gb'
    quietly gen double `ciprefix'1 = `glo'
    quietly gen double `ciprefix'2 = `ghi'
    quietly gen time = _n - 1
    foreach v of local lagsrc {
        forvalues i = 1/`lag' {
            capture confirm name `v'_`i'
            if !_rc quietly gen double `v'_`i' = L`i'.`v'
        }
    }
    foreach v in `outvars' `lagout' {
        char `v'[slp_irf] 1
    }

    local shockname `x_spec'
    if (`ivdum' > 0) local shockname `endg_names'
    local lev = round(100*(1 - 2*`ztail'), .01)

    ereturn post `b' `V', esample(`esamp') obs(`T')
    ereturn matrix results = `results'
    ereturn matrix ci = `irc'
    ereturn matrix se = `se'
    ereturn scalar min_lambda = `minl'
    ereturn scalar min_rss = `minrss'
    ereturn scalar lambda = `usmooth'*`minl'
    ereturn scalar h = `h'
    ereturn scalar h1 = `h1'
    ereturn scalar lag = `lag'
    ereturn scalar level = `lev'
    ereturn local depvar "`y_spec'"
    ereturn local shock "`shockname'"
    ereturn local vmat "`vmat'"
    ereturn local recursive "`recursive'"
    ereturn local cmd "slp_irf"

    matrix results = e(results)
    matrix irc = e(ci)
    matrix ic = e(ci)
    matrix se = e(se)
    scalar min_lambda = e(min_lambda)
    scalar min_rss = e(min_rss)

    di _n as txt "Smooth local projection" _col(49) "Number of obs = " as res %9.0f `T'
    di as txt "Response: " as res "`y_spec'" _col(49) as txt "Horizons      = " as res %9s "`h1'-`h'"
    di as txt "Shock:    " as res "`shockname'" _col(49) as txt "CV lambda     = " as res %9.0g `minl'
    di _col(49) as txt "Lambda used   = " as res %9.0g `usmooth'*`minl'
    _slp_table `bd' `Vd' `lev' `ztail'

    tempvar plot_time
    quietly gen `plot_time' = _n - 1

    // One graph for the first response; with mult under IV, one graph per endogenous variable
    if ("`nodraw'" == ""){
    	if ("`mult'" == "" | `ivdum' == 0){
		local first : word 1 of `shockname'
		local heading `"title("IRF of `y_spec' for shock to `first'")"'
		if `"`title'"' != "" local heading `"title(`title')"'
		local graph_opts
		if "`graphname'" != "" {
			local graph_opts `"name(`graphname', replace)"'
		}
		tw (rarea `glo' `ghi' `plot_time', fcolor(purple%15) lcolor(gs13) lw(none) lpattern(solid)) ///
         (scatter `gb' `plot_time', c(l ) clp(l ) ms(i ) clc(black) mc(black) clw(medthick) legend(off) graphregion(fcolor(255 255 255))) if `plot_time'<=`h', `heading' xtitle("horizon") `graph_opts'
	}
	else{
		local used_panels
		forvalues i=1/`EV' {
			local shift = (`h'+1)*(`i'-1)
			tempvar sc_time 
			quietly gen `sc_time' = `plot_time' - `shift'
			local endg_term : word `i' of `endg_names'
			local heading `"title("IRF of `y_spec' for shock to `endg_term'")"'
			if `"`title'"' != "" local heading `"title(`title')"'
			if "`graphname'" != "" {
				local panel_name `graphname'_`i'
			}
			else {
				local base_name = strtoname("`endg_term'")
				local panel_name `base_name'
				local dup = `i'
				local in_used : list panel_name in used_panels
				while `in_used' {
					local suf _`dup'
					local panel_name = substr("`base_name'", 1, 32 - strlen("`suf'")) + "`suf'"
					local ++dup
					local in_used : list panel_name in used_panels
				}
				local used_panels `used_panels' `panel_name'
			}
		tw (rarea `glo' `ghi' `sc_time', fcolor(purple%15) lcolor(gs13) lw(none) lpattern(solid)) ///
         (scatter `gb' `sc_time', c(l ) clp(l ) ms(i ) clc(black) mc(black) clw(medthick) legend(off) graphregion(fcolor(255 255 255))) if (`shift'<=`plot_time')&(`plot_time'<=`=`i'*(`h'+1)-1'), `heading' name(`panel_name', replace) xtitle("horizon")
		}
	}
    }
        
end


* Split the specification into yvar, then xvar or one (endogenous = instruments) group, and
* controls. Only a top-level parenthesized group containing "=" is the IV group, so operator
* parentheses such as L(0/1).rr stay with their term, inside or outside the group. As in
* ivregress, controls may come before or after the group.
program _slp_parse, sclass
    sreturn clear
    local spec `"`0'"'
    local n = strlen(`"`spec'"')
    local depth 0
    local haseq 0
    local open 0
    local close 0
    forvalues i = 1/`n' {
        local c = substr(`"`spec'"', `i', 1)
        if `"`c'"' == "(" {
            local ++depth
            if `depth' == 1 local start `i'
        }
        else if `"`c'"' == ")" {
            local --depth
            if `depth' < 0 {
                di as error "unmatched ) in specification"
                exit 132
            }
            if `depth' == 0 & `haseq' {
                if `close' {
                    di as error "only one (endogenous = instruments) group is allowed"
                    exit 198
                }
                local open `start'
                local close `i'
                local haseq 0
            }
        }
        else if `"`c'"' == "=" {
            if `depth' != 1 | `haseq' {
                di as error "= may appear only once, inside the (endogenous = instruments) group"
                exit 198
            }
            local haseq 1
        }
    }
    if `depth' != 0 {
        di as error "unmatched ( in specification"
        exit 132
    }
    if `close' {
        local before = substr(`"`spec'"', 1, `open' - 1)
        local inside = substr(`"`spec'"', `open' + 1, `close' - `open' - 1)
        local after = substr(`"`spec'"', `close' + 1, .)
        local eq = strpos(`"`inside'"', "=")
        local endog = substr(`"`inside'"', 1, `eq' - 1)
        local inst = substr(`"`inside'"', `eq' + 1, .)
        gettoken y before : before
        sreturn local endog `endog'
        sreturn local inst `inst'
        sreturn local controls `before' `after'
        sreturn local iv 1
    }
    else {
        gettoken y rest : spec
        gettoken x rest : rest
        if `"`x'"' == "" {
            di as error "shock variable required"
            exit 102
        }
        sreturn local x `x'
        sreturn local controls `rest'
        sreturn local iv 0
    }
    if `"`y'"' == "" {
        di as error "dependent variable required"
        exit 102
    }
    sreturn local y `y'
end

* Expand a factor-variable/time-series varlist into its terms, dropping base and omitted levels
program _slp_terms, rclass
    syntax [varlist(default=none fv ts numeric)]
    local terms
    if "`varlist'" != "" {
        fvexpand `varlist'
        foreach t in `r(varlist)' {
            if !regexm("`t'", "[0-9]+b\.") & !regexm("`t'", "(^|#)[0-9]*o\.") {
                local terms `terms' `t'
            }
        }
    }
    return local terms `terms'
end

* Coefficient table: one row per horizon, standard errors from e(V), band at the given level
program _slp_table
    args b V lev ztail
    tempname z
    scalar `z' = invnormal(1 - `ztail')
    local names : colnames `b'
    local eqs : coleq `b'
    local k = colsof(`b')
    di
    di as txt "{hline 13}{c TT}{hline 47}"
    di as txt %12s "Horizon" " {c |}" %11s "Coef." %11s "Std. err." %~24s "[`lev'% band]"
    di as txt "{hline 13}{c +}{hline 47}"
    local eq0
    forvalues j = 1/`k' {
        local eq : word `j' of `eqs'
        if "`eq'" != "_" & "`eq'" != "`eq0'" {
            di as res %-12s abbrev("`eq'", 12) as txt " {c |}"
            local eq0 `eq'
        }
        local hh : word `j' of `names'
        local hh = substr("`hh'", 2, .)
        local bb = `b'[1, `j']
        local ss = sqrt(`V'[`j', `j'])
        di as txt %12s "`hh'" " {c |}" as res "  " %9.0g `bb' "  " %9.0g `ss' "    " %9.0g `bb' - `z'*`ss' "  " %9.0g `bb' + `z'*`ss'
    }
    di as txt "{hline 13}{c BT}{hline 47}"
end

mata:


// Uniform (cardinal) B-spline basis of degree bdeg evaluated at integer
// horizons h1..H, with knots h1..H extended by bdeg unit steps on each side
// (Cox-de Boor recurrence).
real matrix _slp_bspline(real scalar h1, real scalar H, real scalar bdeg)
{
	real scalar m, hr, nbasis, k, j, i
	real rowvector w, wnext
	real matrix B

	m = H - h1
	hr = m + 1
	nbasis = m + bdeg
	B = J(hr, nbasis, 0)
	// Cardinal B-spline M_{k+1}(u) at integers u = 0, ..., bdeg + 1
	// stored in w[u + 1], starting from M_1(u) = 1[0 <= u < 1].
	w = J(1, bdeg + 2, 0)
	w[1] = 1
	for (k = 1; k <= bdeg; k++) {
		wnext = J(1, bdeg + 2, 0)
		for (j = 1; j <= k; j++) {
			wnext[j + 1] = (j / k) * w[j + 1] + ((k + 1 - j) / k) * w[j]
		}
		w = wnext
	}
	for (i = 0; i <= m; i++) {
		for (j = 1; j <= bdeg; j++) {
			B[i + 1, i + j] = w[bdeg + 2 - j]
		}
	}
	return(B)
}

void function _slp_twirl( real scalar back,
                     real matrix yy,
		     real matrix x,
		     real matrix w,
		     real matrix basis,
		     real scalar h1,
		     real scalar H, 
		     real scalar HR,
		     real scalar NW,
		     real scalar TS,
		     real scalar XS,
		     real scalar r,
		     real scalar EV,
		     real matrix X,
		     real matrix Y,
		     real matrix IDX,
		     real matrix sel,
		     real matrix P)
{
	width = NW * HR	
	IDX = J(TS, 2, .)
	Y = J(TS, 1, .)
	Xb = J(TS, XS, .)
	Xc = J(TS,width,.)
	II = I(HR)
	XSt = XS/EV
	
		
	for(t=1; t<=back; t++) {
		stt = (t-1)*HR + 1
		edd = t*HR
    
		IDX[|stt,1 \ edd,2|] = J(HR, 1, t), range(h1, H,1)
   
		Y[|stt,1 \ edd,1|] = yy[|t,1 \ t,HR|]'
		
		for(i=1; i<=EV; i++) {
			Xb[|stt,(i-1)*XSt+1 \ edd,i*XSt|] = basis*x[t,i]
		}
	
		for(i=1; i<=NW; i++){
			Xc[|stt,(i-1)*HR+1 \ edd,i*HR|] = II * w[t,i]
		}
	}

	X = Xb, Xc
	sel = Y :!= .
	IDX = select(IDX, sel)
	Y = select(Y, sel)
	X = select(X, sel)
	P = J(cols(X), cols(X), 0)
        D = I(XSt)
        for (i=1; i<=r; i++) {
		D = D[2..rows(D), 1..cols(D)] - D[1..rows(D)-1, 1..cols(D)]
	}
	P[1::XS, 1::XS] = I(EV) # (D' * D)
} 

void function _slp_cvtwirl( real scalar T,
                     real matrix Y,
		     real matrix X,
		     real matrix P,
		     real matrix P0,
		     real rowvector xs,
		     real matrix basis,
		     real matrix IDX,
			 real matrix ZX, 
		     real scalar h1,
		     real scalar H, 
		     real scalar K,
		     real scalar XS,
		     real rowvector delta,
		     real scalar EV,
			 real scalar nlag,
			 real scalar ztail,
		     string vector lambda_vec,
		     string vmat,
			 real scalar usmooth,
			 string rowvector on,
			 real matrix Q,
			 real matrix Zr,
			 real colvector posA,
			 real colvector inBu,
			 real colvector dates)
{
	min_rss = .
	min_lambda = .
	ind = ceil((IDX[., 1] :/ T) :* K)
	for (l=1; l <= length(lambda_vec); l++){
		lambda_l = strtoreal(lambda_vec[l])
		rss_l = J(K, 1, .)
		for (i=1; i <= K; i++){
			mask_in = (ind :!= i)
			mask_out = (ind :== i)
			Y_in = select(Y, mask_in)
			X_in = select(X, mask_in)
			Y_out = select(Y, mask_out)
			X_out = select(X, mask_out)
			A = quadcross(X_in, X_in) + lambda_l * rows(Y) * ((K - 1) / K) * P + 10^(-10) * rows(Y_in) * P0
			b = quadcross(X_in, Y_in)
			beta = lusolve(A,b)
			rss_l[i,1] = mean((Y_out - X_out * beta):^2)
		}
		avg_rss = mean(rss_l)
		if ((min_rss == .) | (avg_rss < min_rss)) {
			min_rss = avg_rss
			min_lambda = lambda_l
		}
	}
	linked = (H + 1)*EV
        results = J(linked, 1, 0)
        lambda_opt = usmooth* min_lambda
	
	XX = quadcross(X, X)
	XY = quadcross(X, Y)
	
	
	
		
        // P is the penalty in the shock's raw units; the 1e-10 ridge that makes A
        // invertible at lambda = 0 is applied to the standardized coefficients (P0)
        A = XX + lambda_opt * rows(Y) * P + 10^(-10) * rows(Y) * P0
		bread = luinv(A)
        theta = bread * XY
	Bb = I(EV) # basis
	mu = Bb * theta[1..XS, 1]
	

        HR = H + 1 - h1
        if (cols(Q) == 0) {
            u = Y - ZX * theta
            S = X :* (u * J(1, cols(X), 1))
            d = dates[IDX[., 1]]
        }
        else {
            // Two-sample IV scores, one row per date and horizon. A row with an outcome
            // gets X*(Y - X*theta), using the fitted values, so dates where the endogenous
            // variable is missing still count. Every first-stage date adds the effect of its
            // first-stage residual on theta through the first-stage estimates. When both
            // stages use the same dates, the rows equal X*(Y - ZX*theta).
            nZ = cols(Zr)
            nU = rows(Q)
            XSt = XS / EV
            hrow = IDX[., 2] :- h1 :+ 1
            Zrow = Zr[IDX[., 1], .]
            S = J(nU * HR, cols(X), 0)
            keep = J(nU * HR, 1, 0)
            g = (posA[IDX[., 1]] :- 1) :* HR :+ hrow
            S[g, .] = X :* ((Y - X * theta) * J(1, cols(X), 1))
            keep[g] = J(rows(g), 1, 1)
            for (h=1; h<=HR; h++) {
                m = (hrow :== h)
                if (sum(m) == 0) continue
                Rh = quadcross(select(X, m), select(Zrow, m))
                gh = (0::nU-1) :* HR :+ h
                for (i=1; i<=EV; i++) {
                    muk = basis[h, .] * theta[|(i-1)*XSt+1, 1 \ i*XSt, 1|]
                    S[gh, .] = S[gh, .] - (muk / xs[i]) * (Q[|1, (i-1)*nZ+1 \ nU, i*nZ|] * Rh')
                }
                keep[gh] = keep[gh] :| inBu
            }
            d = select(dates[ceil((1::nU*HR) :/ HR)], keep)
            S = select(S, keep)
        }

        // Dates are the units: sum the scores within each date, then apply the
        // Bartlett weights across dates. A date with no rows contributes zero.
        info = panelsetup(d, 1)
        Sd = J(max(d) - min(d) + 1, cols(S), 0)
        Sd[d[info[., 1]] :- min(d) :+ 1, .] = panelsum(S, info)
        meat = quadcross(Sd, Sd)
        if (vmat == "nw") {
            for (i=1; i<=min((nlag, rows(Sd)-1)); i++) {
                Gammai = quadcross(Sd[(i+1)::rows(Sd), .], Sd[1::(rows(Sd)-i), .])
                meat = meat + (1 - i/(nlag+1)) * (Gammai + Gammai')
            }
        }
	
	
        V = bread * meat * bread
	BVB = Bb * V[1::XS, 1::XS] * Bb'
	se = sqrt(diagonal(BVB))
	

       

        conf = J(rows(se), 2, .)
        conf[,1] = mu :+ se * invnormal(ztail)
        conf[,2] = mu :+ se * invnormal(1-ztail)

        // mu is the response to a one-standard-deviation move in the internally
        // standardized shock; delta[i]/xs[i] converts block i back to the requested scale
        fv = J(0, 1, .)
        for (i=1; i<=EV; i++) fv = fv \ J(HR, 1, delta[i] / xs[i])
        mu = mu :* fv
        se = se :* abs(fv)
        conf = conf :* fv
        for (j=1; j<=rows(conf); j++) {
            if (fv[j] < 0) conf[j,] = conf[j,(2,1)]
        }

        // one block of H+1 rows per shock; horizons below h1 stay 0 (results) and missing (irc)
        irc = J(linked, 2, .)
        for (i=1; i<=EV; i++) {
		rs = (i-1)*(H+1) + h1 + 1
		ms = (i-1)*HR + 1
		results[|rs,1 \ i*(H+1),1|] = mu[|ms,1 \ i*HR,1|]
		irc[|rs,1 \ i*(H+1),2|] = conf[|ms,1 \ i*HR,2|]
        }

        // e(V) for the estimated horizons
        Vb = BVB :* (fv * fv')
        _makesymmetric(Vb)

        st_matrix(on[1], results)
        st_matrix(on[2], irc)
	st_matrix(on[3], se)
	st_matrix(on[4], mu')
	st_matrix(on[5], Vb)
	st_numscalar(on[6], min_lambda)
	st_numscalar(on[7], min_rss)
        
}

void function _slp_ivtwirl(real scalar ivdum, real matrix xz, real matrix basis,
		     real matrix X, real matrix sel, real scalar XS, real matrix ZX)
{
	// xz # basis stacks basis*xz[t,i] by date t (rows) and shock i (columns), as in _slp_twirl
	if (ivdum > 0) ZX = select(xz # basis, sel), X[., (XS+1)..cols(X)]
	else ZX = X
}

void function _slp_main(string scalar yvars, string scalar xvars, string scalar wvars,
		     string scalar trcvars, real scalar bdeg, real scalar ivdum,
		     real scalar h1, real scalar H, real scalar r, real scalar EV,
		     real scalar K, real rowvector delta, real scalar nlag, real scalar ztail,
		     string scalar lambdas, string scalar vmat,
		     real scalar usmooth, string scalar outs,
		     string scalar zvars, string scalar vhvars, string scalar inbvars,
		     string scalar hzs, real colvector ids, real matrix xtra,
		     real colvector hd)
{
	real matrix yy, x, w, xz, basis, X, Y, IDX, sel, P, P0, ZX, Zr, Zu, vu, bu, Q
	real colvector oid, hdu, ord, posA, inBu, dates
	real rowvector xs, ws
	real scalar T, HR, TS, XS, XSt, NW, back, i, stt, edd
	yy = st_data(., tokens(yvars))
	x = st_data(., tokens(xvars))
	T = rows(yy)
	w = J(T, 1, 1)
	if (wvars != "") w = w, st_data(., tokens(wvars))
	if (ivdum > 0) xz = st_data(., tokens(trcvars))
	// Controls are not penalized, so rescaling them leaves the shock coefficients unchanged.
	ws = sqrt(diagonal(variance(w)))'
	for (i=1; i<=cols(ws); i++) {
		if (ws[i] == 0 | ws[i] >= .) ws[i] = 1
	}
	w = w :/ ws
	// Scale each shock (fitted values under IV) by its SD net of the controls, so that the
	// 1e-10 ridge and the conditioning of X'X do not depend on the units of the shock or
	// the controls. Under IV the endogenous variables used for the residuals get the same scale.
	xs = sqrt(diagonal(variance(x - w * qrsolve(w, x))))'
	for (i=1; i<=cols(xs); i++) {
		if (xs[i] == 0 | xs[i] >= .) xs[i] = 1
	}
	x = x :/ xs
	if (ivdum > 0) xz = xz :/ xs
	basis = _slp_bspline(h1, H, bdeg)
	HR = H + 1 - h1
	// every date enters; stacked rows whose lead is missing are dropped in _slp_twirl
	back = T
	TS = T * HR
	XS = cols(basis) * EV
	NW = cols(w)
	_slp_twirl(back, yy, x, w, basis, h1, H, HR, NW, TS, XS, r, EV, X, Y, IDX, sel, P)
	_slp_ivtwirl(ivdum, xz, basis, X, sel, XS, ZX)
	// P0 penalizes the standardized coefficients; P restates the penalty in each
	// shock's raw units, so lambda keeps its meaning: block i is divided by xs[i]^2
	P0 = P
	XSt = XS / EV
	for (i=1; i<=EV; i++) {
		stt = XSt*(i-1)+1
		edd = XSt*i
		P[stt::edd, stt::edd] = P0[stt::edd, stt::edd] / xs[i]^2
	}
	// Under IV the first stage runs on the dates where each endogenous variable is observed,
	// which can differ from the dates with an outcome. For every date in either sample,
	// Q holds q_k = (Z'Z)^-1 Z_t v_t for each first stage k (zero outside its sample),
	// ordered by date; posA gives each estimation date's position in that ordering.
	Zr = J(T, 0, .)
	Q = J(0, 0, .)
	posA = J(0, 1, .)
	inBu = J(0, 1, .)
	// hd: each row's period number, used for the Newey-West lags
	dates = hd
	if (ivdum > 0) {
		Zr = st_data(., tokens(zvars)), J(T, 1, 1)
		vu = st_data(., tokens(vhvars))
		bu = st_data(., tokens(inbvars))
		Zu = Zr
		oid = ids
		hdu = hd
		if (rows(xtra) > 0) {
			Zu = Zu \ (xtra[|1, 2 \ rows(xtra), cols(Zr)|], J(rows(xtra), 1, 1))
			vu = vu \ xtra[|1, cols(Zr) + 1 \ rows(xtra), cols(Zr) + EV|]
			bu = bu \ xtra[|1, cols(Zr) + EV + 1 \ rows(xtra), cols(Zr) + 2*EV|]
			oid = oid \ xtra[., 1]
			hdu = hdu \ xtra[., cols(xtra)]
		}
		ord = order(oid, 1)
		Zu = Zu[ord, .]
		vu = vu[ord, .]
		bu = bu[ord, .]
		posA = invorder(ord)[|1 \ T|]
		dates = hdu[ord]
		inBu = rowsum(bu) :> 0
		Q = J(rows(Zu), 0, .)
		for (i=1; i<=EV; i++) {
			Q = Q, (Zu * st_matrix(tokens(hzs)[i])) :* vu[., i]
		}
	}
	_slp_cvtwirl(T, Y, X, P, P0, xs, basis, IDX, ZX, h1, H, K, XS, delta, EV, nlag, ztail, tokens(lambdas), vmat, usmooth, tokens(outs), Q, Zr, posA, inBu, dates)
}
end
