// Molecular assignments and comparisons. Each scheme has its own attribution in sources.html.
const RECORDS = {
  "01": [
    {
      "label": "16",
      "smiles": "CC1CCCC(C)(C)C1=O",
      "ik": "ZPVOLGVTNLDBFI-UHFFFAOYSA-N",
      "formula": "C9H16O",
      "checks": []
    },
    {
      "label": "17",
      "smiles": "C=CCOC(=O)OC1=C(C)CCCC1(C)C",
      "ik": "WBHSTGXKIFWGIV-UHFFFAOYSA-N",
      "formula": "C13H20O3",
      "checks": []
    },
    {
      "label": "18",
      "smiles": "C=CC[C@]1(C)CCCC(C)(C)C1=O",
      "ik": "XBIPTNNODLRKNA-GFCCVEGCSA-N",
      "formula": "C12H20O",
      "checks": [
        {
          "ref": "C12H20O",
          "read": "C12H20O",
          "name": "10.3762/bjoc.10.261 | SI S4 | 18",
          "ion": "[M]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-261-S1.pdf#page=4"
        }
      ]
    },
    {
      "label": "19A,B",
      "smiles": "C=CC[C@]1(C)CCCC(C)(C)C1(C)O",
      "ik": "LLXNANCWWWAONI-PZORYLMUSA-N",
      "formula": "C13H24O",
      "checks": [
        {
          "ref": "C13H24O",
          "read": "C13H24O",
          "name": "10.3762/bjoc.10.261 | SI S5 | 19A,B",
          "ion": "[M]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-261-S1.pdf#page=5"
        }
      ]
    },
    {
      "label": "20",
      "smiles": "C=C1C(C)(C)CCC[C@@]1(C)CCCO[Si](C)(C)C(C)(C)C",
      "ik": "SDHWFQZXTUXMDW-IBGZPJMESA-N",
      "formula": "C19H38OSi",
      "checks": [
        {
          "ref": "C19H38SiO",
          "read": "C19H38OSi",
          "name": "10.3762/bjoc.10.261 | SI S7 | 20",
          "ion": "[M]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-261-S1.pdf#page=7"
        }
      ]
    },
    {
      "label": "12",
      "smiles": "C=C1C(C)(C)CCC[C@@]1(C)CCC(=O)O",
      "ik": "BUZSDTWALJVROI-ZDUSSCGKSA-N",
      "formula": "C13H22O2",
      "checks": [
        {
          "ref": "C13H22O",
          "read": "C13H22O2",
          "name": "10.3762/bjoc.10.261 | SI S8 | 12",
          "ion": "[M]+",
          "expected": "",
          "struct": "",
          "match": false,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-261-S1.pdf#page=8"
        }
      ]
    },
    {
      "label": "10",
      "smiles": "CC1=CC[C@]2(C)CCCC(C)(C)[C@@]23C[C@@H]13",
      "ik": "WXQGPFZDVCRBME-QEJZJMRPSA-N",
      "formula": "C15H24",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 442402 | 10 (drawing)",
          "ion": "",
          "expected": "WXQGPFZDVCRBME-QEJZJMRPSA-N",
          "struct": "WXQGPFZDVCRBME-QEJZJMRPSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/442402"
        }
      ]
    }
  ],
  "02": [
    {
      "label": "7",
      "smiles": "O=CCc1ccccc1",
      "ik": "DTUQWGWMVIHBKE-UHFFFAOYSA-N",
      "formula": "C8H8O",
      "checks": []
    },
    {
      "label": "5",
      "smiles": "c1ccc(CC2SCCCS2)cc1",
      "ik": "NBGQAPJQVZTDQE-UHFFFAOYSA-N",
      "formula": "C11H14S2",
      "checks": []
    },
    {
      "label": "6",
      "smiles": "c1ccc(COC[C@H]2CO2)cc1",
      "ik": "QNYBOILAKBSWFG-JTQLQIEISA-N",
      "formula": "C10H12O2",
      "checks": []
    },
    {
      "label": "8",
      "smiles": "O[C@@H](COCc1ccccc1)CC1(Cc2ccccc2)SCCCS1",
      "ik": "MSKJIOLAEMWMFR-HXUWFJFHSA-N",
      "formula": "C21H26O2S2",
      "checks": [
        {
          "ref": "C21H30NO2S2",
          "read": "C21H30NO2S2",
          "name": "10.3762/bjoc.6.8 | SI DOC | 8 | HRMS",
          "ion": "[M+NH4]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-6-8-S1.doc"
        }
      ]
    },
    {
      "label": "4",
      "smiles": "O=C(Cc1ccccc1)C[C@@H](O)COCc1ccccc1",
      "ik": "VGVLECMZBVMPMG-GOSISDBHSA-N",
      "formula": "C18H20O3",
      "checks": [
        {
          "ref": "C18H21O3",
          "read": "C18H21O3",
          "name": "10.3762/bjoc.6.8 | SI DOC | 4 | HRMS",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-6-8-S1.doc"
        }
      ]
    },
    {
      "label": "9",
      "smiles": "O[C@H](Cc1ccccc1)C[C@@H](O)COCc1ccccc1",
      "ik": "SXOORWOJUXFBFT-QZTJIDSGSA-N",
      "formula": "C18H22O3",
      "checks": []
    },
    {
      "label": "3",
      "smiles": "CC1(C)O[C@H](Cc2ccccc2)C[C@H](COCc2ccccc2)O1",
      "ik": "ZYNHKUNSVHIICK-WOJBJXKFSA-N",
      "formula": "C21H26O3",
      "checks": [
        {
          "ref": "C21H27O3",
          "read": "C21H27O3",
          "name": "10.3762/bjoc.6.8 | SI DOC | 3 | HRMS",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-6-8-S1.doc"
        }
      ]
    },
    {
      "label": "10",
      "smiles": "CC1(C)O[C@H](Cc2ccccc2)C[C@H](CO)O1",
      "ik": "IPXQFDOGAIGBNE-CHWSQXEVSA-N",
      "formula": "C14H20O3",
      "checks": [
        {
          "ref": "C14H20NaO3",
          "read": "C14H20NaO3",
          "name": "10.3762/bjoc.6.8 | SI DOC | 10 | HRMS",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-6-8-S1.doc"
        }
      ]
    },
    {
      "label": "1",
      "smiles": "O=C1O[C@H](Cc2ccccc2)C[C@H]1O",
      "ik": "QDWGWZDQSRYLTG-NXEZZACHSA-N",
      "formula": "C11H12O3",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 10954384 | 1 (drawing)",
          "ion": "",
          "expected": "QDWGWZDQSRYLTG-NXEZZACHSA-N",
          "struct": "QDWGWZDQSRYLTG-NXEZZACHSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/10954384"
        },
        {
          "ref": "C11H12NaO3",
          "read": "C11H12NaO3",
          "name": "10.3762/bjoc.6.8 | SI DOC | 1 | HRMS",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-6-8-S1.doc"
        }
      ]
    }
  ],
  "03": [
    {
      "label": "2a",
      "smiles": "Brc1ccccc1Br",
      "ik": "WQONPSCCEXUXTQ-UHFFFAOYSA-N",
      "formula": "C6H4Br2",
      "checks": []
    },
    {
      "label": "3a",
      "smiles": "CC1(C)OB(c2ccccc2CC2OCCO2)OC1(C)C",
      "ik": "HLZPNSVDDJWTQZ-UHFFFAOYSA-N",
      "formula": "C16H23BO4",
      "checks": []
    },
    {
      "label": "4a",
      "smiles": "c1ccc(-c2ccccc2-c2ccccc2CC2OCCO2)c(CC2OCCO2)c1",
      "ik": "HMQFBBYTRMOWLP-UHFFFAOYSA-N",
      "formula": "C26H26O4",
      "checks": []
    },
    {
      "label": "SPhos",
      "smiles": "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
      "ik": "VNFWTIYUKDMAOP-UHFFFAOYSA-N",
      "formula": "C26H35O2P",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 11269872 | SPhos (drawing)",
          "ion": "",
          "expected": "VNFWTIYUKDMAOP-UHFFFAOYSA-N",
          "struct": "VNFWTIYUKDMAOP-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/11269872"
        }
      ]
    },
    {
      "label": "1a",
      "smiles": "c1ccc2c(c1)ccc1ccc3ccc4ccccc4c3c12",
      "ik": "JKPCLJPYZMKPHM-UHFFFAOYSA-N",
      "formula": "C22H14",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 67444 | 1a (drawing)",
          "ion": "",
          "expected": "JKPCLJPYZMKPHM-UHFFFAOYSA-N",
          "struct": "JKPCLJPYZMKPHM-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/67444"
        }
      ]
    },
    {
      "label": "2b",
      "smiles": "Ic1cccc2cccc(I)c12",
      "ik": "FURHMGVKKGEGMZ-UHFFFAOYSA-N",
      "formula": "C10H6I2",
      "checks": []
    },
    {
      "label": "3b",
      "smiles": "CC1(C)OB(c2ccccc2CC2OCCO2)OC1(C)C",
      "ik": "HLZPNSVDDJWTQZ-UHFFFAOYSA-N",
      "formula": "C16H23BO4",
      "checks": []
    },
    {
      "label": "4b",
      "smiles": "c1ccc(-c2cccc3cccc(-c4ccccc4CC4OCCO4)c23)c(CC2OCCO2)c1",
      "ik": "GICNHHVYZAPONQ-UHFFFAOYSA-N",
      "formula": "C30H28O4",
      "checks": []
    },
    {
      "label": "1b",
      "smiles": "c1ccc2c(c1)ccc1ccc3ccc4ccc5ccccc5c4c3c12",
      "ik": "UOYPNWSDSPYOSN-UHFFFAOYSA-N",
      "formula": "C26H16",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 98863 | 1b (drawing)",
          "ion": "",
          "expected": "UOYPNWSDSPYOSN-UHFFFAOYSA-N",
          "struct": "UOYPNWSDSPYOSN-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/98863"
        }
      ]
    }
  ],
  "04": [
    {
      "label": "27",
      "smiles": "[N-]=[N+]=NCc1cn(S(=O)(=O)c2ccccc2[N+](=O)[O-])c2ccccc12",
      "ik": "WBYNFRRMGMYWAY-UHFFFAOYSA-N",
      "formula": "C15H11N5O4S",
      "checks": []
    },
    {
      "label": "28",
      "smiles": "CC(C)(C)NC(=O)C(c1cn(S(=O)(=O)c2ccccc2[N+](=O)[O-])c2ccccc12)N(Cc1cn(S(=O)(=O)c2ccccc2[N+](=O)[O-])c2ccccc12)C(=O)[C@@]1(C)CCCNC1=O",
      "ik": "LRCHGWIKYHOENK-AKGPCBEQSA-N",
      "formula": "C42H41N7O11S2",
      "checks": []
    },
    {
      "label": "29",
      "smiles": "CC(=O)C(=[N+]=[N-])C(=O)N1CCC[C@](C)(C(=O)N(Cc2cn(S(=O)(=O)c3ccccc3[N+](=O)[O-])c3ccccc23)C(C(=O)NC(C)(C)C)c2cn(S(=O)(=O)c3ccccc3[N+](=O)[O-])c3ccccc23)C1=O",
      "ik": "VQQNHJXHAIFTAU-BONLUEMTSA-N",
      "formula": "C46H43N9O13S2",
      "checks": []
    },
    {
      "label": "30",
      "smiles": "CC(=O)[C@@]12O[C@@]34N(CCC[C@]3(C)C(=O)N(C(C(=O)NC(C)(C)C)c3cn(S(=O)(=O)c5ccccc5[N+](=O)[O-])c5ccccc35)C[C@]43c4ccccc4N(S(=O)(=O)c4ccccc4[N+](=O)[O-])[C@H]13)C2=O",
      "ik": "GMOXGTBDPKRNQF-SUHUZUGKSA-N",
      "formula": "C46H43N7O13S2",
      "checks": []
    }
  ],
  "05": [
    {
      "label": "40",
      "smiles": "O=C1CCCC(=O)C1",
      "ik": "HJSLFCCWAKVHIW-UHFFFAOYSA-N",
      "formula": "C6H8O2",
      "checks": []
    },
    {
      "label": "41",
      "smiles": "CC(C)COC1=CC(=O)CCC1",
      "ik": "FKJAZODXPHIGOL-UHFFFAOYSA-N",
      "formula": "C10H16O2",
      "checks": []
    },
    {
      "label": "42",
      "smiles": "C=CCOC(=O)C1(CC)CCC(OCC(C)C)=CC1=O",
      "ik": "KWDLKGAITKDNKK-UHFFFAOYSA-N",
      "formula": "C16H24O4",
      "checks": [
        {
          "ref": "C16H24O4",
          "read": "C16H24O4",
          "name": "10.3762/bjoc.10.261 | SI S12 | 42",
          "ion": "[M]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-261-S1.pdf#page=12"
        }
      ]
    },
    {
      "label": "43",
      "smiles": "C=CC[C@]1(CC)CCC(OCC(C)C)=CC1=O",
      "ik": "XHJNIYICQJTQBP-OAHLLOKOSA-N",
      "formula": "C15H24O2",
      "checks": [
        {
          "ref": "C15H24O2",
          "read": "C15H24O2",
          "name": "10.3762/bjoc.10.261 | SI S13 | 43",
          "ion": "[M]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-261-S1.pdf#page=13"
        }
      ]
    },
    {
      "label": "38",
      "smiles": "C=CC[C@@]1(CC)C=CC(=O)CC1",
      "ik": "WLQBXBKGVMGNKX-NSHDSACASA-N",
      "formula": "C11H16O",
      "checks": [
        {
          "ref": "C11H16O",
          "read": "C11H16O",
          "name": "10.3762/bjoc.10.261 | SI S14 | 38",
          "ion": "[M]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-261-S1.pdf#page=14"
        }
      ]
    },
    {
      "label": "36",
      "smiles": "CC[C@@]12CCCN3CC[C@]4(c5ccccc5N[C@@H]4CC1)[C@H]32",
      "ik": "YAAIPCQYJYPITK-NCXUSEDFSA-N",
      "formula": "C19H26N2",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 6857472 | 36 (drawing)",
          "ion": "",
          "expected": "YAAIPCQYJYPITK-NCXUSEDFSA-N",
          "struct": "YAAIPCQYJYPITK-NCXUSEDFSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/6857472"
        },
        {
          "ref": "C22H30N2O2",
          "read": "C19H26N2",
          "name": "PubChem CID 227613 | 36 (printed name: aspidospermine)",
          "ion": "M",
          "expected": "ARQOGCYMPUOVHK-ZHHKINOHSA-N",
          "struct": "YAAIPCQYJYPITK-NCXUSEDFSA-N",
          "match": false,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/227613"
        }
      ]
    }
  ],
  "06": [
    {
      "label": "Kaempferol",
      "smiles": "O=c1c(O)c(-c2ccc(O)cc2)oc2cc(O)cc(O)c12",
      "ik": "IYRMWMYZSQPJKC-UHFFFAOYSA-N",
      "formula": "C15H10O6",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 5280863 | Kaempferol (drawing)",
          "ion": "",
          "expected": "IYRMWMYZSQPJKC-UHFFFAOYSA-N",
          "struct": "IYRMWMYZSQPJKC-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/5280863"
        }
      ]
    },
    {
      "label": "4",
      "smiles": "CC(=O)Oc1ccc(-c2oc3cc(OC(C)=O)cc(OC(C)=O)c3c(=O)c2OC(C)=O)cc1",
      "ik": "UXAYHERJWMTSFV-UHFFFAOYSA-N",
      "formula": "C23H18O10",
      "checks": []
    },
    {
      "label": "5",
      "smiles": "CC(=O)Oc1ccc(-c2oc3cc(OCc4ccccc4)cc(OC(C)=O)c3c(=O)c2OC(C)=O)cc1",
      "ik": "AXVRNJYAXJDCBS-UHFFFAOYSA-N",
      "formula": "C28H22O9",
      "checks": []
    },
    {
      "label": "6",
      "smiles": "COc1ccc(-c2oc3cc(OCc4ccccc4)cc(O)c3c(=O)c2O)cc1",
      "ik": "REZHUXSYKIBWDJ-UHFFFAOYSA-N",
      "formula": "C23H18O6",
      "checks": []
    },
    {
      "label": "7",
      "smiles": "COCOc1c(-c2ccc(OC)cc2)oc2cc(OCc3ccccc3)cc(O)c2c1=O",
      "ik": "WYNUSUBASGWYLK-UHFFFAOYSA-N",
      "formula": "C25H22O7",
      "checks": [
        {
          "ref": "C25H22O7Na",
          "read": "C25H22NaO7",
          "name": "10.3762/bjoc.11.135 | SI S3 | 7",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=3"
        }
      ]
    },
    {
      "label": "8",
      "smiles": "COCOc1c(-c2ccc(OC)cc2)oc2cc(OCc3ccccc3)cc(OCC=C(C)C)c2c1=O",
      "ik": "RSTFDRVYENQUAS-UHFFFAOYSA-N",
      "formula": "C30H30O7",
      "checks": [
        {
          "ref": "C30H31O7",
          "read": "C30H31O7",
          "name": "10.3762/bjoc.11.135 | SI S4 | 8",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=4"
        }
      ]
    },
    {
      "label": "9",
      "smiles": "COCOc1c(-c2ccc(OC)cc2)oc2c(CC=C(C)C)c(OCc3ccccc3)cc(O)c2c1=O",
      "ik": "NDFABHYIXXTSLD-UHFFFAOYSA-N",
      "formula": "C30H30O7",
      "checks": [
        {
          "ref": "C30H31O7",
          "read": "C30H31O7",
          "name": "10.3762/bjoc.11.135 | SI S5 | 9",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=5"
        }
      ]
    },
    {
      "label": "10",
      "smiles": "COc1ccc(-c2oc3c(CC=C(C)C)c(OCc4ccccc4)cc(O)c3c(=O)c2O)cc1",
      "ik": "AKWVHIXFNRVQJQ-UHFFFAOYSA-N",
      "formula": "C28H26O6",
      "checks": [
        {
          "ref": "C28H26O6Na",
          "read": "C28H26NaO6",
          "name": "10.3762/bjoc.11.135 | SI S6 | 10",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=6"
        }
      ]
    },
    {
      "label": "3",
      "smiles": "COc1ccc(-c2oc3c(CC=C(C)C)c(O)cc(O)c3c(=O)c2O)cc1",
      "ik": "TUUXBSASAQJECY-UHFFFAOYSA-N",
      "formula": "C21H20O6",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 5318980 | 3 (drawing)",
          "ion": "",
          "expected": "TUUXBSASAQJECY-UHFFFAOYSA-N",
          "struct": "TUUXBSASAQJECY-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/5318980"
        },
        {
          "ref": "C21H21O6",
          "read": "C21H21O6",
          "name": "10.3762/bjoc.11.135 | SI S7 | 3",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=7"
        }
      ]
    }
  ],
  "07": [
    {
      "label": "3",
      "smiles": "COc1ccc(-c2oc3c(CC=C(C)C)c(O)cc(O)c3c(=O)c2O)cc1",
      "ik": "TUUXBSASAQJECY-UHFFFAOYSA-N",
      "formula": "C21H20O6",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 5318980 | 3 (drawing)",
          "ion": "",
          "expected": "TUUXBSASAQJECY-UHFFFAOYSA-N",
          "struct": "TUUXBSASAQJECY-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/5318980"
        },
        {
          "ref": "C21H21O6",
          "read": "C21H21O6",
          "name": "10.3762/bjoc.11.135 | SI S7 | 3",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=7"
        }
      ]
    },
    {
      "label": "13",
      "smiles": "COc1ccc(-c2oc3c(CC=C(C)C)c(O[C@@H]4O[C@H](COC(C)=O)[C@@H](OC(C)=O)[C@H](OC(C)=O)[C@H]4OC(C)=O)cc(O)c3c(=O)c2O)cc1",
      "ik": "UOWHQWOXJZWEFZ-YISZFUAMSA-N",
      "formula": "C35H38O15",
      "checks": []
    },
    {
      "label": "2",
      "smiles": "COc1ccc(-c2oc3c(CC=C(C)C)c(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)cc(O)c3c(=O)c2O)cc1",
      "ik": "IYCPMVXIUPYNHI-WPKKLUCLSA-N",
      "formula": "C27H30O11",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 5745470 | 2 (stereo reference)",
          "ion": "",
          "expected": "IYCPMVXIUPYNHI-WPKKLUCLSA-N",
          "struct": "IYCPMVXIUPYNHI-WPKKLUCLSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/5745470"
        },
        {
          "ref": "C27H31O11",
          "read": "C27H31O11",
          "name": "10.3762/bjoc.11.135 | SI S10 | 2",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=10"
        }
      ]
    },
    {
      "label": "15",
      "smiles": "CC(=O)OC[C@H]1O[C@H](Br)[C@H](OC(C)=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O",
      "ik": "CYAYKKUWALRRPA-RGDJUOJXSA-N",
      "formula": "C14H19BrO9",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 101776 | 15 (stereo reference)",
          "ion": "",
          "expected": "CYAYKKUWALRRPA-RGDJUOJXSA-N",
          "struct": "CYAYKKUWALRRPA-RGDJUOJXSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/101776"
        }
      ]
    },
    {
      "label": "16",
      "smiles": "CC(=O)O[C@@H]1[C@@H](OC(C)=O)[C@H](C)O[C@@H](Br)[C@@H]1OC(C)=O",
      "ik": "XUZQAPSYNYIKSR-YTYCZEAOSA-N",
      "formula": "C12H17BrO7",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 11131940 | 16 (stereo reference)",
          "ion": "",
          "expected": "XUZQAPSYNYIKSR-YTYCZEAOSA-N",
          "struct": "XUZQAPSYNYIKSR-YTYCZEAOSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/11131940"
        }
      ]
    },
    {
      "label": "14",
      "smiles": "COc1ccc(-c2oc3c(CC=C(C)C)c(O[C@@H]4O[C@H](COC(C)=O)[C@@H](OC(C)=O)[C@H](OC(C)=O)[C@H]4OC(C)=O)cc(O)c3c(=O)c2O[C@@H]2O[C@@H](C)[C@H](OC(C)=O)[C@@H](OC(C)=O)[C@H]2OC(C)=O)cc1",
      "ik": "OYZOGMZCOYRDPJ-UOBOCXAASA-N",
      "formula": "C47H54O22",
      "checks": [
        {
          "ref": "C47H55O22",
          "read": "C47H55O22",
          "name": "10.3762/bjoc.11.135 | SI S8 | 14",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=8"
        }
      ]
    },
    {
      "label": "1",
      "smiles": "COc1ccc(-c2oc3c(CC=C(C)C)c(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)cc(O)c3c(=O)c2O[C@@H]2O[C@@H](C)[C@H](O)[C@@H](O)[C@H]2O)cc1",
      "ik": "TZJALUIVHRYQQB-XLRXWWTNSA-N",
      "formula": "C33H40O15",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 5318997 | 1 (stereo reference)",
          "ion": "",
          "expected": "TZJALUIVHRYQQB-XLRXWWTNSA-N",
          "struct": "TZJALUIVHRYQQB-XLRXWWTNSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/5318997"
        },
        {
          "ref": "C33H40O15Na",
          "read": "C33H40NaO15",
          "name": "10.3762/bjoc.11.135 | SI S9 | 1",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-11-135-S1.pdf#page=9"
        }
      ]
    }
  ],
  "08": [
    {
      "label": "8",
      "smiles": "C=CC[C@H]1O[C@@H]1CO",
      "ik": "YOVZDDKWHHGULM-PHDIDXHHSA-N",
      "formula": "C6H10O2",
      "checks": []
    },
    {
      "label": "9",
      "smiles": "C=CC[C@@H](O)CCO",
      "ik": "OZOKKOWYBNSFPC-ZCFIWIBFSA-N",
      "formula": "C6H12O2",
      "checks": [
        {
          "ref": "C6H12O2",
          "read": "C6H12O2",
          "name": "10.3762/bjoc.5.14 | SI DOC | 9 | Anal. Calcd",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-5-14-S1.doc"
        }
      ]
    },
    {
      "label": "10",
      "smiles": "C=CC[C@@H]1CCOC(c2ccc(OC)cc2)O1",
      "ik": "JXDQIHLJGRRGEL-KWCCSABGSA-N",
      "formula": "C14H18O3",
      "checks": [
        {
          "ref": "C14H18O3",
          "read": "C14H18O3",
          "name": "10.3762/bjoc.5.14 | SI DOC | 10 | Anal. Calcd",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-5-14-S1.doc"
        }
      ]
    },
    {
      "label": "11",
      "smiles": "C=CC[C@H](CCO)OCc1ccc(OC)cc1",
      "ik": "FOIGLMURPFWGQV-CQSZACIVSA-N",
      "formula": "C14H20O3",
      "checks": [
        {
          "ref": "C14H20O3",
          "read": "C14H20O3",
          "name": "10.3762/bjoc.5.14 | SI DOC | 11 | Anal. Calcd",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-5-14-S1.doc"
        }
      ]
    },
    {
      "label": "7",
      "smiles": "C=CC[C@H](C[C@H](O)C#Cc1ccccc1)OCc1ccc(OC)cc1",
      "ik": "HNNRDDMCLDJWLV-IFMALSPDSA-N",
      "formula": "C22H24O3",
      "checks": [
        {
          "ref": "C22H24O3",
          "read": "C22H24O3",
          "name": "10.3762/bjoc.5.14 | SI DOC | 7 | Anal. Calcd",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-5-14-S1.doc"
        }
      ]
    }
  ],
  "09": [
    {
      "label": "18",
      "smiles": "CC1C(=O)CCCC1=O",
      "ik": "VSGJHHIAMHUZKF-UHFFFAOYSA-N",
      "formula": "C7H10O2",
      "checks": []
    },
    {
      "label": "19",
      "smiles": "CC1(CCC=O)C(=O)CCCC1=O",
      "ik": "PSMYASDGNWHELY-UHFFFAOYSA-N",
      "formula": "C10H14O3",
      "checks": []
    },
    {
      "label": "20",
      "smiles": "CC1(CCC=C(Br)Br)C(=O)CCCC1=O",
      "ik": "QMIZIOCEMUYKRJ-UHFFFAOYSA-N",
      "formula": "C11H14Br2O2",
      "checks": []
    },
    {
      "label": "21",
      "smiles": "CC1(CC/C=C\\Br)C(=O)CCCC1=O",
      "ik": "YBSAATMFJATLJQ-BAQGIRSFSA-N",
      "formula": "C11H15BrO2",
      "checks": []
    },
    {
      "label": "22",
      "smiles": "C[C@]12CCC=C[C@@]1(O)CCCC2=O",
      "ik": "LWWBTTDKPRUDKK-GHMZBOCLSA-N",
      "formula": "C11H16O2",
      "checks": []
    },
    {
      "label": "23",
      "smiles": "C[C@]12CCC=C[C@@]1(O[Si](C)(C)C)CCCC2=O",
      "ik": "YYQRLKXTVHFLJJ-ZIAGYGMSSA-N",
      "formula": "C14H24O2Si",
      "checks": []
    },
    {
      "label": "24",
      "smiles": "C[C@]12CCC=C[C@@]1(O[Si](C)(C)C)CCC=C2OS(=O)(=O)C(F)(F)F",
      "ik": "QUQMBXFEEGCXEN-ZIAGYGMSSA-N",
      "formula": "C15H23F3O4SSi",
      "checks": []
    },
    {
      "label": "25",
      "smiles": "CC1=C=CCCC(=O)/C=C\\CC1",
      "ik": "KQNTXKQWSQVEMJ-UITAMQMPSA-N",
      "formula": "C11H14O",
      "checks": [
        {
          "ref": "C11H14NaO",
          "read": "C11H14NaO",
          "name": "10.3762/bjoc.7.104 | SI S5 | 25",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-7-104-S1.pdf#page=5"
        }
      ]
    }
  ],
  "10": [
    {
      "label": "12",
      "smiles": "C=C(C)[C@H]1CC(=O)[C@@](C)(CO)[C@H](C(=C)C)C1",
      "ik": "MPKHASQODUCTTB-DYEKYZERSA-N",
      "formula": "C14H22O2",
      "checks": []
    },
    {
      "label": "15",
      "smiles": "C=C(C)[C@H]1CC(=O)[C@@](C)(COC(C)=O)[C@H](C(=C)C)C1",
      "ik": "WNOXZOLCVDPRGS-YCPHGPKFSA-N",
      "formula": "C16H24O3",
      "checks": []
    },
    {
      "label": "16",
      "smiles": "C=C(C)[C@H]1CC(O)[C@@](C)(COC(C)=O)[C@H](C(=C)C)C1",
      "ik": "PGXGDUGGHJPNJY-LAUKHSQWSA-N",
      "formula": "C16H26O3",
      "checks": []
    },
    {
      "label": "9",
      "smiles": "C=C(C)[C@H]1CC[C@@](C)(CO)[C@H](C(=C)C)C1",
      "ik": "FACANVJZYJNDBN-IHRRRGAJSA-N",
      "formula": "C14H24O",
      "checks": []
    },
    {
      "label": "17",
      "smiles": "C=C(C)[C@H]1CC[C@@](C)(C=O)[C@H](C(=C)C)C1",
      "ik": "QCXPJIIDZXXECZ-IHRRRGAJSA-N",
      "formula": "C14H22O",
      "checks": []
    },
    {
      "label": "3",
      "smiles": "C=C[C@]1(C)CC[C@H](C(=C)C)C[C@H]1C(=C)C",
      "ik": "OPFTUNCRGUEPRZ-SOUVJXGZSA-N",
      "formula": "C15H24",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 94854330 | 3 (drawing)",
          "ion": "",
          "expected": "OPFTUNCRGUEPRZ-SOUVJXGZSA-N",
          "struct": "OPFTUNCRGUEPRZ-SOUVJXGZSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/94854330"
        }
      ]
    }
  ],
  "11": [
    {
      "label": "28",
      "smiles": "C=C(C)[C@@H]1[C@@H](O)C[C@@H](C)[C@@]2(O)[C@H]1C=C(CO)C[C@]1(O)C(=O)C(C)=C[C@@H]21",
      "ik": "BFWCDTPIXNCICW-VRFCIIAJSA-N",
      "formula": "C20H28O5",
      "checks": [
        {
          "ref": "C20H28O5Na",
          "read": "C20H28NaO5",
          "name": "10.1039/D0SC02829K | SI S31 | 28",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC8159391.1/SC-011-D0SC02829K-s001.pdf#page=31"
        }
      ]
    },
    {
      "label": "29",
      "smiles": "C=C(C)[C@@H]1C(=O)C[C@@H](C)[C@@]2(O)[C@H]1C=C(C=O)C[C@]1(O)C(=O)C(C)=C[C@@H]21",
      "ik": "UMVWZAXQZZWTOH-QEUCBDMBSA-N",
      "formula": "C20H24O5",
      "checks": [
        {
          "ref": "C20H26O5",
          "read": "C20H25O5",
          "name": "10.1039/D0SC02829K | SI S32 | 29",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": false,
          "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC8159391.1/SC-011-D0SC02829K-s001.pdf#page=32"
        }
      ]
    },
    {
      "label": "1",
      "smiles": "C=C(C)[C@@H]1C(=O)C[C@@H](C)[C@@]2(O)[C@H]1C=C(CO)C[C@]1(O)C(=O)C(C)=C[C@@H]21",
      "ik": "BSVMBYATENQPHV-QEUCBDMBSA-N",
      "formula": "C20H26O5",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 24866563 | 1 (drawing)",
          "ion": "",
          "expected": "BSVMBYATENQPHV-QEUCBDMBSA-N",
          "struct": "BSVMBYATENQPHV-QEUCBDMBSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/24866563"
        },
        {
          "ref": "C20H26O5Na",
          "read": "C20H26NaO5",
          "name": "10.1039/D0SC02829K | SI S33 | 1",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC8159391.1/SC-011-D0SC02829K-s001.pdf#page=33"
        }
      ]
    }
  ],
  "12": [
    {
      "label": "9",
      "smiles": "O=Cc1ccc(O)cc1O",
      "ik": "IUNJCFABHJZSKB-UHFFFAOYSA-N",
      "formula": "C7H6O3",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 7213 | 9 (drawing)",
          "ion": "",
          "expected": "IUNJCFABHJZSKB-UHFFFAOYSA-N",
          "struct": "IUNJCFABHJZSKB-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/7213"
        }
      ]
    },
    {
      "label": "10",
      "smiles": "O=Cc1cc(I)c(O)cc1O",
      "ik": "KKVWXHXWLUUJLI-UHFFFAOYSA-N",
      "formula": "C7H5IO3",
      "checks": [
        {
          "ref": "C7H5IO3",
          "read": "C7H5IO3",
          "name": "10.3762/bjoc.8.123 | SI S2 | 10",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=2"
        }
      ]
    },
    {
      "label": "11",
      "smiles": "C=CCOc1cc(OCC=C)c(C=O)cc1I",
      "ik": "YZBHJJAFXDAKRY-UHFFFAOYSA-N",
      "formula": "C13H13IO3",
      "checks": [
        {
          "ref": "C13H13IO3",
          "read": "C13H13IO3",
          "name": "10.3762/bjoc.8.123 | SI S3 | 11",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=3"
        }
      ]
    },
    {
      "label": "Br-reagent",
      "smiles": "C=C(CBr)OC",
      "ik": "MALRJHQIKRJCMN-UHFFFAOYSA-N",
      "formula": "C4H7BrO",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 11788384 | Br-reagent (drawing)",
          "ion": "",
          "expected": "MALRJHQIKRJCMN-UHFFFAOYSA-N",
          "struct": "MALRJHQIKRJCMN-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/11788384"
        }
      ]
    },
    {
      "label": "13",
      "smiles": "C=CCOc1cc(OCC(C)=O)c(C=O)cc1I",
      "ik": "YTNGVRSZWHVCPW-UHFFFAOYSA-N",
      "formula": "C13H13IO4",
      "checks": [
        {
          "ref": "C13H13IO4",
          "read": "C13H13IO4",
          "name": "10.3762/bjoc.8.123 | SI S5 | 13",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=5"
        }
      ]
    },
    {
      "label": "12",
      "smiles": "C=CCOc1cc(O)c(C=O)cc1I",
      "ik": "DJPGIEVKTADRQC-UHFFFAOYSA-N",
      "formula": "C10H9IO3",
      "checks": [
        {
          "ref": "C10H9IO3",
          "read": "C10H9IO3",
          "name": "10.3762/bjoc.8.123 | SI S4 | 12",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=4"
        }
      ]
    },
    {
      "label": "ketal-reagent",
      "smiles": "COC(C)(C)OC",
      "ik": "HEWZVZIVELJPQZ-UHFFFAOYSA-N",
      "formula": "C5H12O2",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 6495 | ketal-reagent (drawing)",
          "ion": "",
          "expected": "HEWZVZIVELJPQZ-UHFFFAOYSA-N",
          "struct": "HEWZVZIVELJPQZ-UHFFFAOYSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/6495"
        }
      ]
    },
    {
      "label": "14",
      "smiles": "C=CCOc1cc2c(cc1I)[C@@H](O)[C@@H](C(C)=O)O2",
      "ik": "YJXVUTOIPBAWPL-CHWSQXEVSA-N",
      "formula": "C13H13IO4",
      "checks": [
        {
          "ref": "C13H13IO4",
          "read": "C13H13IO4",
          "name": "10.3762/bjoc.8.123 | SI S6 | 14",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=6"
        }
      ]
    },
    {
      "label": "15",
      "smiles": "C=CCOc1cc2c(cc1I)[C@@H](O)[C@@H](C(C)(C)O)O2",
      "ik": "XESMNFVJECMPBT-OLZOCXBDSA-N",
      "formula": "C14H17IO4",
      "checks": [
        {
          "ref": "C14H17IO4",
          "read": "C14H17IO4",
          "name": "10.3762/bjoc.8.123 | SI S7 | 15",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=7"
        }
      ]
    },
    {
      "label": "16",
      "smiles": "C=CCOc1cc2c(cc1I)[C@H]1OC(C)(C)OC(C)(C)[C@H]1O2",
      "ik": "PARLIRIBFGTIMB-CABCVRRESA-N",
      "formula": "C17H21IO4",
      "checks": [
        {
          "ref": "C17H21IO4Na",
          "read": "C17H21INaO4",
          "name": "10.3762/bjoc.8.123 | SI S8 | 16",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=8"
        }
      ]
    },
    {
      "label": "17",
      "smiles": "CC1(C)O[C@@H]2c3cc(I)c(O)cc3O[C@@H]2C(C)(C)O1",
      "ik": "LHXOBEVZEJKOPV-NEPJUHHUSA-N",
      "formula": "C14H17IO4",
      "checks": [
        {
          "ref": "C14H17IO4",
          "read": "C14H17IO4",
          "name": "10.3762/bjoc.8.123 | SI S9 | 17",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=9"
        }
      ]
    },
    {
      "label": "18",
      "smiles": "CC1(C)O[C@@H]2c3cc(I)c(O[Si](C)(C)C(C)(C)C)cc3O[C@@H]2C(C)(C)O1",
      "ik": "AJTBUOHBKLETBR-SJORKVTESA-N",
      "formula": "C20H31IO4Si",
      "checks": [
        {
          "ref": "C20H31IO4SiNa",
          "read": "C20H31INaO4Si",
          "name": "10.3762/bjoc.8.123 | SI S10 | 18",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=10"
        }
      ]
    },
    {
      "label": "alkyne-reagent",
      "smiles": "C#CC(OCC)(OCC)OCC",
      "ik": "MXIIFPFEQROLEO-UHFFFAOYSA-N",
      "formula": "C9H16O3",
      "checks": []
    },
    {
      "label": "19",
      "smiles": "CCOC(=O)C#Cc1cc2c(cc1O[Si](C)(C)C(C)(C)C)O[C@H]1[C@@H]2OC(C)(C)OC1(C)C",
      "ik": "HZFNEHUYMGOPEN-YADHBBJMSA-N",
      "formula": "C25H36O6Si",
      "checks": [
        {
          "ref": "C25H36O6",
          "read": "C25H36O6Si",
          "name": "10.3762/bjoc.8.123 | SI S11 | 19",
          "ion": "M",
          "expected": "",
          "struct": "",
          "match": false,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=11"
        }
      ]
    },
    {
      "label": "20",
      "smiles": "CCOC(=O)C#Cc1cc2c(cc1O)O[C@H]1[C@@H]2OC(C)(C)OC1(C)C",
      "ik": "OCXCXGWGNNKYQY-SJORKVTESA-N",
      "formula": "C19H22O6",
      "checks": [
        {
          "ref": "C19H23O6",
          "read": "C19H23O6",
          "name": "10.3762/bjoc.8.123 | SI S11 | 20",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=11"
        }
      ]
    },
    {
      "label": "21",
      "smiles": "CC1(C)O[C@@H]2c3cc4ccc(=O)oc4cc3O[C@@H]2C(C)(C)O1",
      "ik": "LOTXQPPJKIUMBH-CABCVRRESA-N",
      "formula": "C17H18O5",
      "checks": [
        {
          "ref": "C17H18O5Na",
          "read": "C17H18NaO5",
          "name": "10.3762/bjoc.8.123 | SI S12 | 21",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=12"
        }
      ]
    },
    {
      "label": "1",
      "smiles": "CC(C)(O)[C@H]1Oc2cc3oc(=O)ccc3cc2[C@H]1O",
      "ik": "AIQSGHBQRRSBCN-OLZOCXBDSA-N",
      "formula": "C14H14O5",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 92261439 | 1 (drawing)",
          "ion": "",
          "expected": "AIQSGHBQRRSBCN-OLZOCXBDSA-N",
          "struct": "AIQSGHBQRRSBCN-OLZOCXBDSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/92261439"
        },
        {
          "ref": "C14H15O5",
          "read": "C14H15O5",
          "name": "10.3762/bjoc.8.123 | SI S13 | 1",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-8-123-S1.pdf#page=13"
        }
      ]
    }
  ],
  "13": [
    {
      "label": "(E,E)-farnesol",
      "smiles": "CC(C)=CCC/C(C)=C/CC/C(C)=C/CO",
      "ik": "CRDAMVZIKSXKFV-YFVJMOTDSA-N",
      "formula": "C15H26O",
      "checks": [
        {
          "ref": "",
          "read": "",
          "name": "PubChem CID 445070 | (E,E)-farnesol (drawing)",
          "ion": "",
          "expected": "CRDAMVZIKSXKFV-YFVJMOTDSA-N",
          "struct": "CRDAMVZIKSXKFV-YFVJMOTDSA-N",
          "match": true,
          "url": "https://pubchem.ncbi.nlm.nih.gov/compound/445070"
        }
      ]
    },
    {
      "label": "14",
      "smiles": "COC(=O)C(C)([Se]C)C(O)CC/C(C)=C/CC/C(C)=C/CCc1ccoc1",
      "ik": "VIHRMASHHSDTRT-SCNFBCNRSA-N",
      "formula": "C22H34O4Se",
      "checks": []
    },
    {
      "label": "13",
      "smiles": "C/C(=C\\CCc1ccoc1)CC/C=C(\\C)CCCO",
      "ik": "HJZSIHPGWOELMK-ANSQBLEFSA-N",
      "formula": "C17H26O2",
      "checks": [
        {
          "ref": "C17H26O2Na",
          "read": "C17H26NaO2",
          "name": "10.3762/bjoc.10.252 | SI S16 | 13",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=16"
        }
      ]
    },
    {
      "label": "15",
      "smiles": "C=C(CO)C(O)CC/C(C)=C/CC/C(C)=C/CCc1ccoc1",
      "ik": "FXILSHRIIHRLTL-UIBPQKGBSA-N",
      "formula": "C20H30O3",
      "checks": [
        {
          "ref": "C20H30O3Na",
          "read": "C20H30NaO3",
          "name": "10.3762/bjoc.10.252 | SI S3 | 15",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=3"
        }
      ]
    },
    {
      "label": "16",
      "smiles": "C=C(CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C)C(O)CC/C(C)=C/CC/C(C)=C/CCc1ccoc1",
      "ik": "OKGHEYKOLAWZTN-FAPVJKTESA-N",
      "formula": "C36H48O3Si",
      "checks": [
        {
          "ref": "C36H48O3SiNa",
          "read": "C36H48NaO3Si",
          "name": "10.3762/bjoc.10.252 | SI S4 | 16",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=4"
        }
      ]
    },
    {
      "label": "17",
      "smiles": "CCOC(=O)CC/C(=C/CC/C(C)=C/CC/C(C)=C/CCc1ccoc1)CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
      "ik": "WQYCXKZZUZLDFL-YEPARJBDSA-N",
      "formula": "C40H54O4Si",
      "checks": [
        {
          "ref": "C40H54O4SiNa",
          "read": "C40H54NaO4Si",
          "name": "10.3762/bjoc.10.252 | SI S4 | 17",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=4"
        }
      ]
    },
    {
      "label": "17-NOE",
      "smiles": "CCOC(=O)CC/C(=C/CC/C(C)=C/CC/C(C)=C/CCc1ccoc1)CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
      "ik": "WQYCXKZZUZLDFL-YEPARJBDSA-N",
      "formula": "C40H54O4Si",
      "checks": [
        {
          "ref": "C40H54O4SiNa",
          "read": "C40H54NaO4Si",
          "name": "10.3762/bjoc.10.252 | SI S4 | 17-NOE",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=4"
        }
      ]
    },
    {
      "label": "18",
      "smiles": "C/C(=C\\CC/C(C)=C/CCc1ccoc1)CC/C=C(/CCC=O)CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
      "ik": "MRQFLHREDDDCRV-MDFHSRQISA-N",
      "formula": "C38H50O3Si",
      "checks": [
        {
          "ref": "C38H50O3SiNa",
          "read": "C38H50NaO3Si",
          "name": "10.3762/bjoc.10.252 | SI S5 | 18",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=5"
        }
      ]
    },
    {
      "label": "19",
      "smiles": "CCOC(=O)CC(O)CC/C(=C/CC/C(C)=C/CC/C(C)=C/CCc1ccoc1)CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
      "ik": "YVQYUOMFEIGHNW-FUNRFNILSA-N",
      "formula": "C42H58O5Si",
      "checks": [
        {
          "ref": "C42H58O5SiNa",
          "read": "C42H58NaO5Si",
          "name": "10.3762/bjoc.10.252 | SI S6 | 19",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=6"
        }
      ]
    },
    {
      "label": "20",
      "smiles": "CCOC(=O)[C@H](C)[C@H](O)CC/C(=C/CC/C(C)=C/CC/C(C)=C/CCc1ccoc1)CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
      "ik": "HZJUPUXUIKGLSS-XSRXCPJKSA-N",
      "formula": "C43H60O5Si",
      "checks": [
        {
          "ref": "C43H60O5SiNa",
          "read": "C43H60NaO5Si",
          "name": "10.3762/bjoc.10.252 | SI S6 | 20",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=6"
        }
      ]
    },
    {
      "label": "21",
      "smiles": "CCOC(=O)[C@H](C)[C@H](O)CC/C(=C/CC/C(C)=C/CC/C(C)=C/CCc1ccoc1)CO",
      "ik": "MXSJYEAWYGIQPS-APARTHHOSA-N",
      "formula": "C27H42O5",
      "checks": [
        {
          "ref": "C27H42O5Na",
          "read": "C27H42NaO5",
          "name": "10.3762/bjoc.10.252 | SI S7 | 21",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-10-252-S1.pdf#page=7"
        }
      ]
    }
  ],
  "14": [
    {
      "label": "19",
      "smiles": "C=C[C@H](O)[C@H]1COC(C)(C)O1",
      "ik": "SGAHBTSLTNIYOK-NKWVEPMBSA-N",
      "formula": "C8H14O3",
      "checks": []
    },
    {
      "label": "20",
      "smiles": "C=C[C@H](OC(=O)c1ccccc1)[C@H](O)CO",
      "ik": "OCTRRLWVKYVKGM-MNOVXSKESA-N",
      "formula": "C12H14O4",
      "checks": [
        {
          "ref": "C12H14O4Na",
          "read": "C12H14NaO4",
          "name": "10.3762/bjoc.12.255 | SI S4 | 20",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-12-255-S1.pdf#page=4"
        }
      ]
    },
    {
      "label": "(S)-10",
      "smiles": "C=C[C@@H](C=O)OC(=O)c1ccccc1",
      "ik": "JRRYNPDCRAQZFB-JTQLQIEISA-N",
      "formula": "C11H10O3",
      "checks": []
    }
  ],
  "15": [
    {
      "label": "14",
      "smiles": "C=CCC(CC=C)C(=O)Nc1ccccc1-c1ccccc1",
      "ik": "HCVQFUWBIPQKHG-UHFFFAOYSA-N",
      "formula": "C20H21NO",
      "checks": [
        {
          "ref": "C20H22NO",
          "read": "C20H22NO",
          "name": "10.3762/bjoc.9.113 | SI S6 | 14",
          "ion": "[M+H]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-9-113-S1.pdf#page=6"
        }
      ]
    },
    {
      "label": "iminolactone B",
      "smiles": "C=CCC1CC(O)COC1=Nc1ccccc1-c1ccccc1",
      "ik": "JGIFNJAPYNDUPT-UHFFFAOYSA-N",
      "formula": "C20H21NO2",
      "checks": []
    },
    {
      "label": "iminolactone C",
      "smiles": "C=CCC1CC(CO)OC1=Nc1ccccc1-c1ccccc1",
      "ik": "FEOPOVHUFIHAGD-UHFFFAOYSA-N",
      "formula": "C20H21NO2",
      "checks": [
        {
          "ref": "C20H21NO2Na",
          "read": "C20H21NNaO2",
          "name": "10.3762/bjoc.9.113 | SI S6 | iminolactone C",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-9-113-S1.pdf#page=6"
        }
      ]
    },
    {
      "label": "glutamic acid",
      "smiles": "NC(CCC(=O)O)C(=O)O",
      "ik": "WHUUTDBJXJRKMK-UHFFFAOYSA-N",
      "formula": "C5H9NO4",
      "checks": []
    },
    {
      "label": "15",
      "smiles": "O=C1CCC(CO)O1",
      "ik": "NSISJFFVIMQBRN-UHFFFAOYSA-N",
      "formula": "C5H8O3",
      "checks": []
    },
    {
      "label": "16",
      "smiles": "O=C1CCC(COCc2ccccc2)O1",
      "ik": "JVPPZBQIEINDEG-UHFFFAOYSA-N",
      "formula": "C12H14O3",
      "checks": []
    },
    {
      "label": "17",
      "smiles": "C=CCC1CC(COCc2ccccc2)OC1=O",
      "ik": "SEMRCSVTIGUAHF-UHFFFAOYSA-N",
      "formula": "C15H18O3",
      "checks": [
        {
          "ref": "C15H18O3Na",
          "read": "C15H18NaO3",
          "name": "10.3762/bjoc.9.113 | SI S9 | 17",
          "ion": "[M+Na]+",
          "expected": "",
          "struct": "",
          "match": true,
          "url": "https://www.beilstein-journals.org/bjoc/content/supplementary/1860-5397-9-113-S1.pdf#page=9"
        }
      ]
    }
  ]
};
