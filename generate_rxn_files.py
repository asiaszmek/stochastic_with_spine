from lxml import etree
#import argparse
import sys



def read_in_files(flist):
    roots = []
    species = set()
    specie_diff = {}
    rxn_ids = set()
    my_rxn_file = etree.Element("ReactionScheme")

    for fname_xml in flist:
        print(fname_xml)
        tree = etree.parse(fname_xml)
        roots.append(tree.getroot())
        for son in roots[-1]:
            if son.tag == "Specie":
                specie_id = son.attrib["id"]
                specie_kdiff = son.attrib["kdiff"]
                species.add(specie_id)
                if specie_id in specie_diff:
                    if specie_diff[specie_id]!= specie_kdiff:
                        print(specie_id, specie_diff[specie_id], specie_kdiff)
                else:
                    specie_diff[specie_id] = specie_kdiff
                    my_rxn_file.append(son)
            elif son.tag == "Reaction":
                if son.attrib["id"] in rxn_ids:
                    print(son.attrib["id"], " already exists", fname_xml)
                else:
                    rxn_ids.add(son.attrib["id"])
                    my_rxn_file.append(son)
    return my_rxn_file

flist_pip_cycling = [
    "Rxn_module_Ca.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_SOCE.xml",
    "Rxn_module_RyR2CaM_KeizerSmith.xml",
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_SERCA3.xml",
    "Rxn_module_Tubby.xml"
    ]

flist_pip_cycling_ca = [
    "Rxn_module_Ca.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_SOCE.xml",
    "Rxn_module_RyR2CaM_KeizerSmith.xml",
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_SERCA3.xml",
    "Rxn_module_CalciumGreen.xml"
    ]

flist_pip_cycling_ca_old_age = [
    "Rxn_module_Ca_old_age.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_IP3R_oxi.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_SOCE.xml",
    "Rxn_module_RyR2CaM_KeizerSmith.xml",
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_RyR2_KeizerSmith.xml",
    "Rxn_module_RyR3.xml",
    "Rxn_module_SERCA3.xml",
    "Rxn_module_CalciumGreen.xml"
    ]

flist_no_ER_ctrl = [
    "Rxn_module_Ca.xml",
    "Rxn_module_CaCbuf.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_RyR2CaM_KeizerSmith_no_release.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_SOCE.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R_no_release.xml"
    ]

flist_no_ER_ctrl_SA = [
    "Rxn_module_Ca.xml",
    "Rxn_module_CaCbuf.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_RyR2CaM_KeizerSmith_no_release.xml",
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_SERCA3.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_SOCE.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R_no_release.xml"
    ]

flist_no_ER_spine_basal = [
    "Rxn_module_Ca.xml",
    "Rxn_module_CaCbuf.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_RyR2CaM_KeizerSmith.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_SOCE.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml"

    ]
flist_no_ER_spine_HFGlu = [
    "Rxn_module_Ca.xml",
    "Rxn_module_GluBuf.xml",
    "Rxn_module_RyR2CaM_KeizerSmith.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_SOCE.xml",
    ]

flist_no_ER_spine_HFGlu_IP3 = flist_no_ER_spine_HFGlu+[
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml"
]

flist_no_ER_spine_basal_IP3 = flist_no_ER_spine_basal + [
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml"
]

flist_no_ER_spine_basal_old_age = [
    "Rxn_module_Ca_old_age.xml",
    "Rxn_module_RyR2CaM_KeizerSmith.xml",
    "Rxn_module_SERCA2.xml",
    "Rxn_module_RyR2_KeizerSmith.xml",
    "Rxn_module_SOCE.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
     "Rxn_module_GluBuf.xml",
    ]

flist_no_ER_IP3_spine_basal_old_age = flist_no_ER_spine_basal_old_age + [
    "Rxn_module_mGLuR.xml",
    
    ]


flist_ER_spine_basal = flist_no_ER_spine_basal + [
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_SERCA3.xml",
    ]

flist_ER_spine_HFGlu = flist_no_ER_spine_HFGlu + [
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_SERCA3.xml",
    ]

flist_ER_IP3_spine_basal_old_age = flist_no_ER_IP3_spine_basal_old_age+ [
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_SERCA3.xml",
    "Rxn_module_RyR3.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
    ]
flist_ER_spine_basal_IP3 = flist_ER_spine_basal + [
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
]
flist_ER_spine_HFGlu_IP3 = flist_ER_spine_HFGlu + [
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
]

flist_ER_spine_basal_old_age = flist_no_ER_spine_basal_old_age + [
    "Rxn_module_RyR3CaM_KeizerSmith.xml",
    "Rxn_module_SERCA3.xml",
    "Rxn_module_RyR3.xml",
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
    ]
flist_ER_spine_stim = flist_ER_spine_basal 

flist_ER_spine_stim_IP3 = flist_ER_spine_stim + [
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
]
flist_no_ER_spine_stim = flist_no_ER_spine_basal 
flist_no_ER_spine_stim_IP3 = flist_no_ER_spine_stim + [
    "Rxn_module_mGLuR.xml",
    "Rxn_module_IP3R.xml",
    "Rxn_module_GluBuf.xml",
]

flist_ER_spine_stim_old_age = flist_ER_spine_basal_old_age + ["Rxn_module_CaCbuf.xml"]
    
flist_no_ER_spine_stim_old_age = flist_no_ER_spine_basal_old_age + ["Rxn_module_CaCbuf.xml"]

flist_ER_IP3_spine_stim_old_age = flist_ER_IP3_spine_basal_old_age + ["Rxn_module_CaCbuf.xml"]
    
flist_no_ER_IP3_spine_stim_old_age = flist_no_ER_IP3_spine_basal_old_age + ["Rxn_module_CaCbuf.xml"]


flist_ER_spine_stim_Fluo4FF = flist_ER_spine_stim + [
    "Rxn_module_Fluo4FF.xml",
    ]

flist_ER_spine_stim_Fluo4FF_IP3 = flist_ER_spine_stim + [
    "Rxn_module_Fluo4FF.xml", "Rxn_module_mGLuR.xml", "Rxn_module_IP3R.xml"]

flist_no_ER_spine_stim_Fluo4FF = flist_no_ER_spine_stim + [
     "Rxn_module_Fluo4FF.xml"]

flist_no_ER_spine_stim_Fluo4FF_IP3 = flist_no_ER_spine_stim + [
    "Rxn_module_Fluo4FF.xml", "Rxn_module_mGLuR.xml", "Rxn_module_IP3R.xml"]

flist_ER_spine_stim_OGB5N = flist_ER_spine_stim + [
    "Rxn_module_OGB5N.xml",
    ]

flist_ER_spine_stim_OGB5N_IP3 = flist_ER_spine_stim + [
    "Rxn_module_OGB5N.xml", "Rxn_module_mGLuR.xml", "Rxn_module_IP3R.xml"]

flist_no_ER_spine_stim_OGB5N = flist_no_ER_spine_stim + [
     "Rxn_module_OGB5N.xml"]

flist_no_ER_spine_stim_OGB5N_IP3 = flist_no_ER_spine_stim + [
    "Rxn_module_OGB5N.xml", "Rxn_module_mGLuR.xml", "Rxn_module_IP3R.xml"]


flist_ER_spine_stim_jRGECO1 = flist_ER_spine_HFGlu + [
    "Rxn_module_jRGECO1.xml",
]

flist_no_ER_spine_stim_jRGECO1 = flist_no_ER_spine_HFGlu + [
     "Rxn_module_jRGECO1.xml"]


flist_ER_spine_stim_Fluo4FF_old_age = flist_ER_spine_stim_old_age + ["Rxn_module_CaCbuf.xml",
    "Rxn_module_Fluo4FF.xml",
    ]
flist_no_ER_spine_stim_Fluo4FF_old_age = flist_no_ER_spine_stim_old_age + [
    "Rxn_module_CaCbuf.xml", "Rxn_module_Fluo4FF.xml"]

flist_small_neck_RyR3 = [
    "Rxn_module_RyR3_CaM_no_release.xml",
    "Rxn_module_Ca.xml",
    ]

flist_ER_spine_stim_Fluo5F = flist_ER_spine_stim + [
    "Rxn_module_Fluo5F.xml",
    ]

flist_ER_spine_stim_Fluo5F_IP3 = flist_ER_spine_stim + [
    "Rxn_module_Fluo5F.xml", "Rxn_module_mGLuR.xml", "Rxn_module_IP3R.xml"]

flist_no_ER_spine_stim_Fluo5F = flist_no_ER_spine_stim + [
     "Rxn_module_Fluo5F.xml"]

flist_no_ER_spine_stim_Fluo5F_IP3 = flist_no_ER_spine_stim + [
    "Rxn_module_Fluo5F.xml", "Rxn_module_mGLuR.xml", "Rxn_module_IP3R.xml"]


if __name__ == "__main__":
    
    # 1 no mGluR no RyR
    my_rxn_f = read_in_files(flist_pip_cycling)
    with  open("Rxn_pip_cycling.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_ctrl)
    with  open("Rxn_no_ER_ctrl.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_ctrl_SA)
    with  open("Rxn_no_ER_ctrl_SA.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))


        
    my_rxn_f = read_in_files(flist_pip_cycling_ca)
    with  open("Rxn_pip_cycling_CaDye.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_pip_cycling_ca_old_age)
    with  open("Rxn_pip_cycling_old_age_CaDye.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))
    
    my_rxn_f = read_in_files(flist_no_ER_spine_basal)
    with  open("Rxn_no_spine_ER_bas.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_basal_IP3)
    with  open("Rxn_no_spine_ER_IP3_bas.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_basal)
    with  open("Rxn_spine_ER_bas.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_basal_IP3)
    with  open("Rxn_spine_ER_IP3_bas.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim)
    with  open("Rxn_no_spine_ER.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_stim)
    with  open("Rxn_spine_ER.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_IP3)
    with  open("Rxn_no_spine_ER_IP3.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_stim_IP3)
    with  open("Rxn_spine_ER_IP3.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_Fluo4FF)
    with  open("Rxn_no_spine_ER_Fluo4FF.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f1 = read_in_files(flist_ER_spine_stim_Fluo4FF)
    with  open("Rxn_spine_ER_Fluo4FF.xml", "w") as f1:
        f1.write(etree.tostring(my_rxn_f1, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_Fluo4FF_IP3)
    with  open("Rxn_no_spine_ER_IP3_Fluo4FF.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f1 = read_in_files(flist_ER_spine_stim_Fluo4FF_IP3)
    with  open("Rxn_spine_ER_IP3_Fluo4FF.xml", "w") as f1:
        f1.write(etree.tostring(my_rxn_f1,
                                pretty_print=True).decode("utf-8"))

    my_rxn_f1 = read_in_files(flist_no_ER_spine_stim_OGB5N)
    with  open("Rxn_no_spine_ER_OGB5N.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f1, pretty_print=True).decode("utf-8"))

    my_rxn_f1 = read_in_files(flist_ER_spine_stim_OGB5N)
    with  open("Rxn_spine_ER_OGB5N.xml", "w") as f1:
        f1.write(etree.tostring(my_rxn_f1, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_OGB5N_IP3)
    with  open("Rxn_no_spine_ER_IP3_OGB5N.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f1 = read_in_files(flist_ER_spine_stim_OGB5N_IP3)
    with  open("Rxn_spine_ER_IP3_OGB5N.xml", "w") as f1:
        f1.write(etree.tostring(my_rxn_f1, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_Fluo5F)
    with  open("Rxn_no_spine_ER_Fluo5F.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f1 = read_in_files(flist_ER_spine_stim_Fluo5F)
    with  open("Rxn_spine_ER_Fluo5F.xml", "w") as f1:
        f1.write(etree.tostring(my_rxn_f1, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_Fluo5F_IP3)
    with  open("Rxn_no_spine_ER_IP3_Fluo5F.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f1 = read_in_files(flist_ER_spine_stim_Fluo5F_IP3)
    with  open("Rxn_spine_ER_IP3_Fluo5F.xml", "w") as f1:
        f1.write(etree.tostring(my_rxn_f1, pretty_print=True).decode("utf-8"))  

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_jRGECO1)
    with  open("Rxn_no_spine_ER_jRGECO1.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_stim_jRGECO1)
    with  open("Rxn_spine_ER_jRGECO1.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))
   
    my_rxn_f = read_in_files(flist_no_ER_spine_basal_old_age)
    with  open("Rxn_no_spine_ER_bas_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_basal_old_age)
    with  open("Rxn_spine_ER_bas_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_IP3_spine_basal_old_age)
    with  open("Rxn_no_spine_ER_IP3_bas_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_IP3_spine_basal_old_age)
    with  open("Rxn_spine_ER_IP3_bas_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_IP3_spine_stim_old_age)
    with  open("Rxn_no_spine_ER_IP3_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_IP3_spine_stim_old_age)
    with  open("Rxn_spine_ER_IP3_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))


    my_rxn_f = read_in_files(flist_no_ER_spine_stim_old_age)
    with  open("Rxn_no_spine_ER_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_stim_old_age)
    with  open("Rxn_spine_ER_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_no_ER_spine_stim_Fluo4FF_old_age)
    with  open("Rxn_no_spine_ER_Fluo4FF_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))

    my_rxn_f = read_in_files(flist_ER_spine_stim_Fluo4FF_old_age)
    with  open("Rxn_spine_ER_Fluo4FF_old_age.xml", "w") as f:
        f.write(etree.tostring(my_rxn_f, pretty_print=True).decode("utf-8"))
