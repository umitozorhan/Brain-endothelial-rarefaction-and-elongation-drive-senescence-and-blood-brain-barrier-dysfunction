# Gene sets for AddModuleScore.
# All six sets are scored together, in this order, because control-gene sampling
# depends on the input. Removing sets would change the scores slightly.
# Senescence score = senescence_up - senescence_down.
geneSets <- list(
  Mg_Id = c("P2ry12","Fcrls","Trem2","Tmem119","Cx3cr1","Hexb","Tgfbr1","Sparc","P2ry13","Olfml3",
            "Adgrg1","C1qa","C1qb","C1qc","Csf1r","Fcgr3","Ly86","Laptm5"),
  mTORC1 = c("Pycr1","Shmt1","Asns","Sesn2","Slc7a11","Cth","Psat1","Aldh18a1","Atf5","Rnd1","Aldh1l2",
             "Eif4ebp1","Phgdh","Slc1a5","Slc1a4","Got1","Rars","Cdr2l","Mars","Shmt2","Cars","Mthfd2",
             "Pfkp","Sars","Vegfa","Vldlr","Ak1","Apln","Avpi1","Bak1","Bax","Cdkn1a","Ddx39","Dpp7",
             "Hmox1","Nme1","Pdxp","Srxn1","Stc1","Lrrc59","M6pr","Nampt","Nudcd2","Rab5if","Sap30",
             "Sigmar1","Stt3b","Chac1","Ero1l","Pck2","Pdk1","Vars"),
  senescence_up = c("Cdkn1a","Trp53","Zmat3","Bbc3","Ddit3","Atf4","Tlr4","Emp1","Pdgfa","Gdf15",
                    "Serpine1","Edn1","Mdm2","Trp53inp1","Sesn2","Plaur"),
  senescence_down = c("Lmnb1","Mki67","Pcna","Top2a","Uhrf1","Cdc6","Ccnb1","Cdk1","E2f1","Rrm2",
                      "Cldn5","Ocln","Pla2g4a","Nos3"),
  apoptosis = c("Fas","Fasl","Tnfrsf1a","Tnfrsf10b","Fadd","Traf2","Bax","Bak1","Bid","Bbc3","Pmaip1",
                "Bcl2l11","Apaf1","Cycs","Diablo","Casp8","Casp9","Casp3","Casp7","Anxa1","Mfge8"),
  p53 = c("Cdk5r1","F2r","Rack1","Ptpn14","Ccng1","Dgka","Vdr","Zbtb16","Xpc","Ercc5","Cdkn1a","Procr",
          "Cd82","Tm4sf1","Fdxr","Cdkn2b","Cdkn2a","Ier3","Mxd4","Tnni1","Tspyl2","Gpx2","Irak1","Hspa4l",
          "Ralgds","Gadd45a","Zfp36l1","Ei24","Btg2","Rgs16","Irag2","Tsc22d1","Fgf13","Ddit3","Atf3",
          "Serpinb5","Plk3","Cd81","Bak1","Upp1","Alox8","Kif13b","Jag2","Plk2","Tnfsf9","Zmat3","Ninj1",
          "Traf4","Ccnk","Tpd52l1","Apaf1","Sphk1","Prmt2","Hint1","Rad9a","S100a4","Trp63","Prkab1",
          "Vamp8","Ier5","St14","Acvr1b","S100a10","Ndrg1","Klf4","Hdac3","Klk8","Trib3","Def6","Slc7a11",
          "Sdc1","Tob1","Phlda3","Abcc5","Pmm1","Fbxw7","Socs1","Ddb2","Ppm1d","Sec61a1","Blcap","Rpl36",
          "Ctsf","Wwp1","Pidd1","Txnip","Foxo3","Polh","Wrap73","Sfn","Nupr1","Iscu","Rrp8","Elp1","Coq8a",
          "Retsat","Tm7sf3","Vwa5a","Dcxr","Rps27l","Aen","Rchy1","Steap3","Ankra2","Abhd4","Triap1",
          "Cgrrf1","Tprkb","Fam162a","Cdkn2aip","Nol8","Dram1","Pitpnc1","Osgin1","Rap2b","Ddit4","Rnf19b",
          "Dnttip2","Tax1bp3","Trafd1","Ip6k2","Cyfip2","Ppp1r15a","Slc19a2","Perp","Rrad","H1f2","Baiap2",
          "Pom121","Ifi30","Eps8l2","Clca2","Slc35d1","Ccp110","Mapkapk3","Gls2","Zfp365","Rad51c","Plxnb2",
          "Sesn1","Tchh","Sertad3","Rab40c","Hexim1","Csrnp2","Rhbdf2","Nudt15","Abat","H2ac25","H2aj","Ada",
          "Ak1","App","Bmp2","Btg1","Ccnd2","Ccnd3","Ctsd","Mknk2","Epha2","Stom","Ephx1","Fas","Fos","Fuca1",
          "Gm2a","Hbegf","Hmox1","Hras","Il1a","Casp1","Inhbb","Itgb4","Jun","Krt17","Ldhb","Lif","Mxd1",
          "Mdm2","Slc3a2","Nhlh2","Notch1","Pcna","Pdgfa","Ptpre","Pvt1","Rb1","Rpl18","Rps12","Rxra","Sat1",
          "Sp1","Tap1","Tcn2","Tgfa","Tgfb1","Trp53","Cebpa","Cdh13","Bax"))

add_scores <- function(obj) {
  obj <- AddModuleScore(obj, features = geneSets, name = "Module_", seed = 1)
  obj$mTORC1_Score     <- obj$Module_2
  obj$Senescence_Total <- obj$Module_3 - obj$Module_4
  obj
}

# ED2h: Kiss T. et al., 2020, GeroScience, Table 2 senescence core genes (DOI: 10.1007/s11357-020-00177-1).
# Scored on its own (not part of geneSets above), as in the senescence multi-method analysis (03_score_all.R).
kiss2020_core <- c("Cdkn2a","Bmi1","Trp53","Hmga1","Chek1","Chek2","Prodh","Tnfrsf10b","Cdkn1a","Dao")
