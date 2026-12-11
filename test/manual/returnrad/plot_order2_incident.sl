#!/usr/bin/env isis-script

%% 2nd order of the returning radiation of relxillBB for the mock table (a = 0.998, kTbb = 2 keV, logxi = 2,
%% logN = 18), with RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT: order 1 (xillver reflection of F_1, the returning flux of the
%% primary) vs. order 1 + mirrored-order1 (F_2 = R[F_1]) vs. order 1 +
%% reflected-order1 (F_2 = R[X(F_1)]). The reflection of F_2 is not tabulated, so F_2 is re-emitted as a mirror (upper limit), and N_xill
%% of the order-1 reflection is the one of F_1. See order2_incident.md and doc/environment_variables.md. Plots:
%%  - plots/relxillBB_order2_nxill.pdf: energy flux (N_xill) of the incident spectrum F_1 + F_2 of each zone,
%%    and ratio to F_1
%%  - plots/relxillBB_order2_incident.pdf: incident spectra F_1 + F_2 of some zones (normalized by N_xill of
%%    F_1), and ratio to F_1
%%  - plots/relxillBB_order2_observed.pdf: observed spectrum (direct + reflected, and reflected) for the
%%    inclinations 20, 40, 60, 80 deg, and ratio to order 1
%% The numbers of the plots are printed (energy fluxes and N_xill relative to order 1).

_traceback=1;

require("isisscripts");
require("scripts/subs_testSetup.sl");
require("scripts/subs_returnrad.sl");
require("scripts/subs_filenames.sl");

require("create_output_files.sl");

variable ff = "relxillBB";
variable spin = 0.998;
variable Tin = 2.0;
variable logxi = 2.0;
variable logn = 18.0;
variable incl_rframe = 40.0;  %% the rest-frame spectra do not depend on the inclination
variable incls = [20.0, 40.0, 60.0, 80.0];
variable zones_incident = [0, 10, 20, 35, 49];

variable modes = ["order1", "mirrored-order1", "reflected-order1"];
variable mode_labels = ["order 1", "+ mirrored-order1", "+ reflected-order1"];
variable mode_lines = [2, 1, 0];  %% dotted, dashed, solid
variable mode_cols = ["black", CB_COLOR_SCHEME_NB[1], CB_COLOR_SCHEME_NB[0]];

%% band limits [keV] for the printed energy fluxes of the observed spectra
variable bands_lo = [0.1, 0.1, 2.0, 5.0, 10.0, 30.0, 50.0];
variable bands_hi = [300.0, 2.0, 5.0, 10.0, 30.0, 50.0, 300.0];


define set_mode(mode){
   putenv("RELXILL_RRAD_BBODY_MIRRORED=0");
   putenv("RELXILL_RRAD_BBODY_ORDER=1");
   switch(mode)
   { case "order1":           putenv("RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT=off"); }
   { case "mirrored-order1":  putenv("RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT=mirrored-order1"); }
   { case "reflected-order1": putenv("RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT=reflected-order1"); }
   { vmessage(" *** error: unknown mode %s", mode); exit(1); }
}

define reset_env(){
   putenv("RELXILL_WRITE_FILES=0");
   putenv("RELXILL_RRAD_BBODY_ORDER=1");
   putenv("RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT=off");
   putenv("RELXILL_RRAD_BBODY_MIRRORED=0");
}

define get_fname_copy(mode, name){
   return sprintf("./__order2-%s-%s.fits", mode, name);
}

%% writes the diagnostic files of each mode (reflection only) and keeps a copy of the incident spectra of the zones
%% (rframe-bbodyRet: F_1, rframe-bbodyRet-order2: F_2)
define create_rframe_files(){
   variable mode;
   foreach mode (modes){
      clean_output_files();
      set_mode(mode);
      putenv("RELXILL_WRITE_FILES=1");
      load_std_model(ff, get_param_struct(spin, Tin, logxi, logn; incl=incl_rframe));
      set_par("*.boost",-1,0,-10,10);
      () = eval_fun(1,2);
      () = system(sprintf("cp %s %s", getFilenameStruct().rframe.specRet, get_fname_copy(mode, "rframe-bbodyRet")));
      if (mode != "order1"){
	 () = system(sprintf("cp %s %s", getFilenameStruct().rframe.specRetOrder2,
			     get_fname_copy(mode, "rframe-bbodyRet-order2")));
      }
   }
   reset_env();
}

%% incident spectra of the zones, F_1 (+ F_2)
define get_incident(mode){
   variable d = get_2d_data(get_fname_copy(mode, "rframe-bbodyRet"));
   if (mode != "order1"){
      d = add_2d_data(d, get_2d_data(get_fname_copy(mode, "rframe-bbodyRet-order2")));
   }
   return d;
}

%% N_xill of the incident spectrum of each zone
define get_nxill_zones(mode){
   variable d = get_incident(mode);
   variable ii, n = length(d.dat.rlo);
   variable nxill = Double_Type[n];
   _for ii(0, n-1){
      nxill[ii] = get_xillver_norm(d.elo, d.ehi, d.dat.spec[ii,*]);
   }
   return struct{rlo=d.dat.rlo, rhi=d.dat.rhi, nxill=nxill};
}

define plot_nxill(){
   variable nx = Struct_Type[length(modes)];
   variable jj;
   _for jj(0, length(modes)-1){
      nx[jj] = get_nxill_zones(modes[jj]);
   }
   variable rmid = 0.5*(nx[0].rlo + nx[0].rhi);

   variable pl_n = xfig_plot_new(14, 8);
   pl_n.world(1.0, 1000, min(nx[0].nxill)*0.5, max(nx[1].nxill)*2; loglog);
   pl_n.ylabel("$N_\mathrm{xill}$ of $F_1 + F_2$"R);
   variable pl_r = xfig_plot_new(14, 5);
   pl_r.world(1.0, 1000, 0.98, 1.4; xlog);
   pl_r.xlabel("Radius [$r_\mathrm{g}$]"R);
   pl_r.ylabel("ratio to order 1");

   _for jj(0, length(modes)-1){
      pl_n.plot(rmid, nx[jj].nxill; color=mode_cols[jj], line=mode_lines[jj], width=3);
      pl_r.plot(rmid, nx[jj].nxill/nx[0].nxill; color=mode_cols[jj], line=mode_lines[jj], width=3);
   }
   pl_n.add_object(xfig_new_legend(mode_labels, mode_cols, mode_lines, 3, 0.8; labelsize="\footnotesize"R),
		   0.97, 0.97, 0.5, 0.5; world0);
   pl_n.title(sprintf("\mbox{relxillBB, $a = %.3f$, $kT_\mathrm{bb} = %.0f$\,keV: incident spectrum $F_1 + F_2$ of the zones}"R,
		      spin, Tin); size="\footnotesize"R);

   xfig_multiplot(pl_n, pl_r).render(dir_plots + ff + "_order2_nxill.pdf");

   vmessage("\n N_xill of the incident spectrum F_1 + F_2 relative to F_1 (zone, r_mid, mirrored-order1, "
	    + "reflected-order1, ratio of the 2nd orders):");
   variable ii;
   _for ii(0, length(rmid)-1){
      variable rm = nx[1].nxill[ii]/nx[0].nxill[ii], rr = nx[2].nxill[ii]/nx[0].nxill[ii];
      vmessage("  %2d  %8.3f   %.4f   %.4f   %.3f", ii, rmid[ii], rm, rr, (rr-1)/(rm-1));
   }
}

define plot_incident(){
   variable d = Struct_Type[length(modes)];
   variable jj;
   _for jj(0, length(modes)-1){
      d[jj] = get_incident(modes[jj]);
   }
   variable emn = 0.5*(d[0].elo + d[0].ehi);
   variable efac = emn^2/(d[0].ehi - d[0].elo);

   variable ii, iz, ymax = 0.0;
   foreach iz (zones_incident){
      _for jj(0, length(modes)-1){
	 ymax = _max(ymax, max(d[jj].dat.spec[iz,*]*efac/get_xillver_norm(d[0].elo, d[0].ehi, d[0].dat.spec[iz,*])));
      }
   }
   variable pl_s = xfig_plot_new(14, 9);
   pl_s.world(0.1, 300, ymax*1e-6, ymax*3; loglog);
   pl_s.ylabel("$\nu F_\nu$ / $N_\mathrm{xill}$(order 1)"R);
   variable pl_r = xfig_plot_new(14, 6);
   pl_r.world(0.1, 300, 0.5, 100; loglog);
   pl_r.xlabel("Energy [keV]");
   pl_r.ylabel("ratio to order 1");

   variable col, labs = String_Type[length(zones_incident)], cols = String_Type[length(zones_incident)];
   _for ii(0, length(zones_incident)-1){
      iz = zones_incident[ii];
      col = CB_COLOR_SCHEME2_NB[ii];
      cols[ii] = col;
      labs[ii] = sprintf("zone %d, $r = %.1f\,r_\mathrm{g}$"R, iz, 0.5*(d[0].dat.rlo[iz]+d[0].dat.rhi[iz]));
      variable norm = get_xillver_norm(d[0].elo, d[0].ehi, d[0].dat.spec[iz,*]);
      variable ind = where(d[0].dat.spec[iz,*] > 0);
      _for jj(0, length(modes)-1){
	 pl_s.plot(emn, d[jj].dat.spec[iz,*]*efac/norm; color=col, line=mode_lines[jj], width=2);
	 if (jj > 0){
	    pl_r.plot(emn[ind], d[jj].dat.spec[iz,ind]/d[0].dat.spec[iz,ind]; color=col, line=mode_lines[jj], width=2);
	 }
      }
   }
   pl_s.add_object(xfig_new_legend(labs, cols, 0, 2, 0.6; labelsize="\footnotesize"R), 0.03, 0.03, -0.5, -0.5; world0);
   pl_s.add_object(xfig_new_legend(mode_labels, "black", mode_lines, 2, 0.8; labelsize="\footnotesize"R),
		   0.97, 0.03, 0.5, -0.5; world0);
   pl_s.title("\mbox{Incident spectrum $F_1 + F_2$ of the zones}"R; size="\footnotesize"R);

   xfig_multiplot(pl_s, pl_r).render(dir_plots + ff + "_order2_incident.pdf");

   vmessage("\n Incident spectrum F_1 + F_2 relative to F_1, at 10 and 20 kTbb (zone, mirrored-order1, reflected-order1):");
   _for ii(0, length(zones_incident)-1){
      iz = zones_incident[ii];
      variable e;
      foreach e ([10*Tin, 20*Tin]){
	 variable k = where(d[0].elo <= e and d[0].ehi > e)[0];
	 vmessage("  zone %2d, E = %3.0f keV:  %7.2f  %7.2f", iz, e, d[1].dat.spec[iz,k]/d[0].dat.spec[iz,k],
		  d[2].dat.spec[iz,k]/d[0].dat.spec[iz,k]);
      }
   }
}

%% observed spectra (photons/bin) of all modes for one inclination: direct + reflected, and reflected
define get_observed(incl, elo, ehi){
   variable mode, jj, n = length(modes);
   variable tot = Array_Type[n], refl = Array_Type[n];
   _for jj(0, n-1){
      set_mode(modes[jj]);
      load_std_model(ff, get_param_struct(spin, Tin, logxi, logn; incl=incl));
      set_par("*.boost",1,0,-10,10);
      tot[jj] = eval_fun_keV(elo, ehi);
      set_par("*.boost",-1,0,-10,10);
      refl[jj] = eval_fun_keV(elo, ehi);
   }
   reset_env();
   return struct{incl=incl, tot=tot, refl=refl};
}

define print_band_fluxes(o, elo, ehi){
   variable emn = 0.5*(elo+ehi);
   variable kk, jj, line;
   variable comp, specs;
   foreach comp (["D+R", "R"]){
      specs = (comp == "D+R") ? o.tot : o.refl;
      line = sprintf("  incl = %2.0f, %-3s:", o.incl, comp);
      _for kk(0, length(bands_lo)-1){
	 variable ind = where(elo >= bands_lo[kk] and ehi <= bands_hi[kk]);
	 variable f0 = sum(specs[0][ind]*emn[ind]);
	 line += sprintf("  %.4f/%.4f", sum(specs[1][ind]*emn[ind])/f0, sum(specs[2][ind]*emn[ind])/f0);
      }
      vmessage(line);
   }
}

define plot_observed(){
   variable elo, ehi;
   (elo, ehi) = log_grid(0.1, 300, 600);
   variable emn = 0.5*(elo+ehi);
   variable efac = emn^2/(ehi-elo);

   vmessage("\n Observed energy flux relative to order 1 (mirrored-order1 / reflected-order1) in the bands [keV]: "
	    + strjoin(array_map(String_Type, &sprintf, "%g-%g", bands_lo, bands_hi), ", "));

   variable plots = Struct_Type[length(incls)];
   variable ii, jj;
   _for ii(0, length(incls)-1){
      variable o = get_observed(incls[ii], elo, ehi);
      print_band_fluxes(o, elo, ehi);

      variable pl_s = xfig_plot_new(9, 8);
      variable ymax = max(o.tot[1]*efac);
      pl_s.world(0.1, 300, ymax*1e-5, ymax*3; loglog);
      variable pl_r = xfig_plot_new(9, 5);
      pl_r.world(0.1, 300, 0.95, 1000; loglog);
      pl_r.xlabel("Energy [keV]");
      if (ii == 0){
	 pl_s.ylabel("$\nu F_\nu$"R);
	 pl_r.ylabel("ratio to order 1");
      }
      _for jj(0, length(modes)-1){
	 pl_s.plot(emn, o.tot[jj]*efac; color=mode_cols[jj], line=mode_lines[jj], width=3);
	 pl_s.plot(emn, o.refl[jj]*efac; color=mode_cols[jj], line=mode_lines[jj], width=1);
	 if (jj > 0){
	    variable i0 = where(o.tot[0] > 0);
	    pl_r.plot(emn[i0], o.tot[jj][i0]/o.tot[0][i0]; color=mode_cols[jj], line=mode_lines[jj], width=3);
	    i0 = where(o.refl[0] > 0);
	    pl_r.plot(emn[i0], o.refl[jj][i0]/o.refl[0][i0]; color=mode_cols[jj], line=mode_lines[jj], width=1);
	 }
      }
      pl_s.title(sprintf("$i = %.0f^\circ$"R, incls[ii]); size="\footnotesize"R);
      if (ii == 0){
	 pl_s.add_object(xfig_new_legend(mode_labels, mode_cols, mode_lines, 3, 0.6; labelsize="\scriptsize"R),
			 0.03, 0.03, -0.5, -0.5; world0);
      }
      plots[ii] = xfig_multiplot(pl_s, pl_r);
   }

   variable title_lab = xfig_new_text("\mbox{$a = 0.998$, $kT_\mathrm{bb} = 2$\,keV: direct + reflected (thick), reflected (thin)}"R;size="\small",x0=20);
   variable c = xfig_new_hbox_compound(plots[0], plots[1], plots[2], plots[3], 0.5);
   c = xfig_new_vbox_compound(title_lab, c,0.3);
   c.render(dir_plots + ff + "_order2_observed.pdf");
}

reset_env();
create_rframe_files();
plot_nxill();
plot_incident();
plot_observed();
