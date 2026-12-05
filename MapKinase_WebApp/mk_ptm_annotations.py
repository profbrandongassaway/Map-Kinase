"""Apply PSP annotations only for the selected PTM modification."""

from MapKinase_WebApp.d2_psp_regulatorysites import annotate_ptm_dataset
from MapKinase_WebApp.d2_psp_kinasesubstrates import annotate_ptm_dataset_with_kinases
from MapKinase_WebApp.mk_ptm_types import normalize_ptm_type


def annotate_selected_ptm_dataset(dataset, species, modification_type, regulatory_map_provider, kinase_map_provider):
    modification_type = normalize_ptm_type(modification_type)
    if modification_type == "other":
        return dataset
    annotated = {**dataset, **annotate_ptm_dataset(dataset, species, regulatory_map_provider(), modification_type)}
    if modification_type == "phosphorylation":
        annotated = {**annotated, **annotate_ptm_dataset_with_kinases(annotated, species, kinase_map_provider(), modification_type)}
    return annotated
