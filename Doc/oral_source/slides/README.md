# Source de `Doc/presentation_parties_A_B_C.pptx`

Deck de soutenance (Parties A, B et C, puis annexes : réserve et codes épurés) sur le template `doc_ref/template-CentraleSupélec-PPT.pptx`
(python-pptx ; animations et transitions écrites en XML dans `anim.py`). Depuis ce dossier :

    mkdir layers img
    python -c "import zipfile; zipfile.ZipFile('../../../doc_ref/template-CentraleSupélec-PPT.pptx').extract('ppt/media/image2.png', 'tpl')"
    python extract_layers.py tpl/ppt/media/image2.png layers    # anneaux du logo découpés en calques tournants
    python thom_schema.py img/thom_schema.png
    python corner_schema.py img/corner_schema.png
    python build_deck.py ../../../doc_ref/template-CentraleSupélec-PPT.pptx ../../../figures ../../presentation_parties_A_B_C.pptx

Paquets : python-pptx, lxml, pillow, pygments, numpy, scipy, matplotlib. Les figures viennent des notebooks A, B et C
(Partie C : `figures/C_*.png` et `Doc/img_partie_C/`).
L'annexe de code est lue directement dans `cavity/` par `code_annex.py` (commentaires et docstrings
retirés, numéros de ligne d'origine conservés).
