"""
Description:

    Allows to extract the KEGG pathway module database from the FTP dump to create a padmet.
    Requires the FTP dump of KEGG, with files ligand/compound/compound, ligand/reaction/reaction and module/module.
::

    usage:
        padmet kegg_to_padmet --kegg_dump=PATH --output=FILE [-v] [--version=VERSION]

    options:
        -h --help   Show help.
        --kegg_dump=PATH    Path to the directory of the KEGG FTP database
        --output=FILE   Path to output, the padmet file.
        --version=VERSION Name of the to give to KEGG version in padmet
        -v  Print info.
"""

from typing import Dict, List, Optional
import os
import logging
from pathlib import Path
from collections import namedtuple, defaultdict

import docopt

import padmet
from padmet.classes import Relation, instantiate_padmet, PadmetSpec

logger = logging.getLogger("padmet:kegg_to_padmet")
logging.basicConfig(level=logging.WARNING)


def command_help():
    """
    Show help for analysis command.
    """
    print(docopt.docopt(doc=__doc__))


def kegg_to_padmet_cli(command_args):
    args: dict = docopt.docopt(doc=__doc__, argv=command_args)
    kegg_dump: Path = Path(args["--kegg_dump"])
    version: str = args["--version"]
    output: str = args["--output"]
    verbose: bool = args["-v"]
    if verbose:
        logger.setLevel(logging.INFO)
    from_kegg_to_padmet(
        kegg_dump_root=kegg_dump, output_file=output, version=version, verbose=True
    )


def parse_kegg_compounds(kegg_dump_root: Path, padmetRef: PadmetSpec):
    """
    Open the <kegg_dump_root>/ligand/compound/compound file and extract some data from it to populate a PADMet file.

    Parameters
    ----------
    kegg_dump_root: Path
        Path to the directory containing the KEGG FTP dump
    padmetRef: PadmetSpec
        a padmet object to add compounds to

    """
    logger.info(
        f"Loading KEGG compounds from {str(kegg_dump_root / "ligand/compound/compound") }"
    )
    with open(
        kegg_dump_root / "ligand/compound/compound", "r"
    ) as kegg_compound_dump_file:
        on_name_flag: bool = False
        compound_identifier: Optional[str] = None
        compound_names: list[str] = []
        for row in kegg_compound_dump_file:        
            row = row.replace("\n", "")
            if on_name_flag and row.split()[0] in [
                "///",
                "ENTRY",
                "FORMULA",
                "EXACT_MASS",
                "MOL_WEIGHT",
                "REMARK",
                "REACTION",
            ]:
                on_name_flag = False
            if row.startswith("///"):
                if compound_identifier is not None:
                    # Save previous compound
                    if compound_identifier not in padmetRef.dicOfNode:
                        padmetRef.createNode(
                            "compound",
                            compound_identifier,
                            {"COMMON_NAME": compound_names},
                        )
                    # Reset parser state
                    on_name_flag = False
                    compound_identifier = None
                    compound_names = []
            elif row.startswith("ENTRY"):
                compound_identifier = row.split()[1]
            elif row.startswith("NAME"):
                compound_default_name = row.replace("NAME", "").strip()
                # Remove the trailing ';' if any.
                if compound_default_name[-1] == ";":
                    compound_default_name = compound_default_name[:-2]
                compound_names = [compound_default_name]
                on_name_flag = True
            elif on_name_flag:
                supplementary_name = row.strip()
                # Remove the trailing ';' if any.
                if supplementary_name[-1] == ";":
                    supplementary_name = supplementary_name[:-1]
                compound_names.append(supplementary_name)
    assert (
        compound_identifier is None
    ), """On a well-defined KEGG dump, every entry is ended by '///', 
            so we should already have recorded this compound to padmet and cleared the parser state."""


def parse_kegg_reactions(kegg_dump_root: Path, padmetRef: PadmetSpec):
    """
    Open the <kegg_dump_root>/ligand/reaction/reaction file and extract some data from It to populate a PADMet file

    Parameters
    ----------
    kegg_dump_root: Path
        Path to the directory containing the KEGG FTP dump
    padmetRef: PadmetSpec
        a padmet object to add reactions to
    """
    logger.info(
        f"Loading KEGG reactions from {str(kegg_dump_root / "ligand/reaction/reaction") }"
    )
    list_of_relations: list[Relation] = []
    with open(
        kegg_dump_root / "ligand/reaction/reaction", "r"
    ) as kegg_reaction_dump_file:
        reaction_identifier: Optional[str] = None
        reaction_names: list[str] = []
        left_side: list[str] = []
        right_side: list[str] = []
        reaction_direction: Optional[str] = None
        ec_number: Optional[str] = None
        for row in kegg_reaction_dump_file:        
            row = row.replace("\n", "")
            # At the end of an entry
            if row.startswith("///"):
                # Save the reaction object
                if reaction_identifier is not None:
                    if reaction_identifier not in padmetRef.dicOfNode:
                        padmetRef.createNode(
                            "reaction",
                            reaction_identifier,
                            {
                                "COMMON_NAME": reaction_names,
                                "DIRECTION": [reaction_direction],
                                "EC-NUMBER": [ec_number],
                            },
                        )
                    # Add substrate/product relations to to the list of reactions
                    # Add the padmet relation between reaction and metabolites to the list of relations
                    if (
                        reaction_direction == "REVERSIBLE"
                        or reaction_direction == "LEFT-TO-RIGHT"
                    ):  # FIXME: how to deal with the two cases, when reaction is reversible?
                        for substrate_compound in left_side:
                            relation = Relation(
                                id_in=reaction_identifier,
                                _type="consumes",
                                id_out=substrate_compound,
                                misc={},
                            )
                            list_of_relations.append(relation)
                        for product_compound in right_side:
                            relation = Relation(
                                id_in=reaction_identifier,
                                _type="produces",
                                id_out=product_compound,
                                misc={},
                            )
                            list_of_relations.append(relation)
                    elif reaction_direction == "RIGHT-TO-LEFT":
                        for substrate_compound in right_side:
                            relation = Relation(
                                id_in=reaction_identifier,
                                _type="consumes",
                                id_out=substrate_compound,
                                misc={},
                            )
                            list_of_relations.append(relation)
                        for product_compound in left_side:
                            relation = Relation(
                                id_in=reaction_identifier,
                                _type="produces",
                                id_out=product_compound,
                                misc={},
                            )
                            list_of_relations.append(relation)

                # Reset the parser state
                reaction_identifier: Optional[str] = None
                reaction_names: list[str] = []
                left_side: list[str] = []
                right_side: list[str] = []
                reaction_direction: Optional[str] = None
                ec_number: Optional[str] = None
            elif row.startswith("ENTRY"):
                reaction_identifier = row.split()[1]
            elif row.startswith("NAME"):
                reaction_default_name = row.replace("NAME", "").strip()
                # Remove the trailing ';' if any.
                if reaction_default_name[-1] == ";":
                    reaction_default_name = reaction_default_name[:-2]
                reaction_names = [reaction_default_name]
                on_name_flag = True
            elif row.startswith("EQUATION"):
                equation = row.replace("EQUATION", "").strip()
                if "<=>" in equation:
                    reaction_direction = "REVERSIBLE"
                    equation_parts: list[str] = equation.split("<=>")
                elif "=>" in equation:
                    reaction_direction = "LEFT-TO-RIGHT"
                    equation_parts: list[str] = equation.split("=>")
                elif "<=" in equation:
                    reaction_direction = "RIGHT-TO-LEFT"
                    equation_parts: list[str] = equation.split("<=")
                else:
                    raise ValueError(
                        f"KEGG reaction equation equation symbol not understood for reaction identifier {reaction_identifier} ({equation}) "
                    )
                left_side: str = equation_parts[0]
                right_side: str = equation_parts[1]
                left_side: list[str] = [item.strip() for item in left_side.split("+")]
                right_side: list[str] = [item.strip() for item in right_side.split("+")]
                # Check for stoechiometry coefficient coefficient
                # An example of reaction equation with stoechiometric coefficient is
                # 'C00404 + n C00001 <=> (n+1) C02174'
                # where 'n' and '(n+1)' are stoechiometric coefficients.
                # As a first approach, we will simply ignore these coefficient and keep only the compound identifier.
                # Another example is 'C00677 + C00039(n) <=> C00013 + C00039(n+1)' for reaction R00379
                # TODO: record stoechiometry in PADMet too.
                left_side = [
                    compound
                    for side_part in left_side
                    for compound_and_trailing in side_part.split(" ")
                    for compound in compound_and_trailing.split("(")
                    # Special case where the stoechiometric coefficient
                    # is set right after the compound identifier (2nd example above.)
                    if compound.startswith("C")
                    # Every compound starts with 'C' in KEGG database.
                ]
                right_side = [
                    compound
                    for side_part in right_side
                    for compound_and_trailing in side_part.split(" ")
                    for compound in compound_and_trailing.split("(")
                    if compound.startswith("C")
                ]
            elif row.startswith("ENZYME"):
                ec_number: str = row.replace("ENZYME", "").strip()
            elif on_name_flag:
                supplementary_name = row.strip()
                # Remove the trailing ';' if any.
                if supplementary_name[-1] == ";":
                    supplementary_name = supplementary_name[:-1]
                reaction_names.append(supplementary_name)

    assert (
        reaction_identifier is None
    ), """On a well-defined KEGG dump, every entry is ended by '///', 
        so we should already have recorded this reaction to padmet and cleared the parser state."""

    # Save the relations
    # Add all the relations to the padmet object
    logger.info("Saving reactions to compound relations")
    for relation_index, relation in enumerate(list_of_relations):
        # logger.info(f"relation {relation_index + 1}/{len(list_of_relations)}")
        if relation.id_in not in padmetRef.dicOfRelationIn:
            padmetRef.dicOfRelationIn[relation.id_in] = []
        padmetRef.dicOfRelationIn[relation.id_in].append(relation)
        if relation.id_out not in padmetRef.dicOfRelationOut:
            padmetRef.dicOfRelationOut[relation.id_out] = []
        padmetRef.dicOfRelationOut[relation.id_out].append(relation)


def parse_kegg_modules(kegg_dump_root: Path, padmetRef: PadmetSpec):
    logger.info(f"Loading KEGG pathway modules from {kegg_dump_root / "module/module"}")
    # with open("tests/test_data/kegg_module", "r") as kegg_module_dump_file:
    with open(kegg_dump_root / "module/module", "r") as kegg_module_dump_file:
        list_of_relations: list[Relation] = []
        module_identifier: Optional[str] = None
        module_names: list[str] = []
        module_reactions: list[str] = []
        on_name_flag: bool = False
        on_reaction_flag: bool = False
        on_complete_organism_flag: bool = False
        for row in kegg_module_dump_file:
            key_part = row[:12].strip()
            value_part = row[12:]
            # Skip the the organism specific section 'COMPLETE', which represents a large proportion of the file
            # we have to avoid passing too much time on this, otherwise, the file load will be very slow       
            if on_complete_organism_flag:
                if key_part == "":
                    continue
                else:
                    on_complete_organism_flag = False
            if on_name_flag and key_part != "":
                on_name_flag = False
            if on_reaction_flag and key_part != "":
                on_reaction_flag = False        
            if key_part.startswith("///"):
                # Save pathway module
                if module_identifier is not None:
                    if module_identifier not in padmetRef.dicOfNode:
                        padmetRef.createNode(
                            "pathway", module_identifier, {"COMMON_NAME": module_names}
                        )
                # Add pathway - reaction relations
                for reaction in module_reactions:
                    relation = Relation(
                        id_in=reaction, _type="is_in_pathway", id_out=module_identifier
                    )
                    list_of_relations.append(relation)
                # Clear parser state for next module
                module_identifier: Optional[str] = None
                module_names: list[str] = []
                module_reactions: list[str] = []            
            elif key_part.startswith("ENTRY"):
                module_identifier = value_part.split()[0]
            elif key_part.startswith("NAME") or on_name_flag:
                module_name = value_part
                # Remove the trailing ';' if any.
                if module_name[-1] == ";":
                    module_name = module_name[:-1]
                module_names.append(module_name)
                on_name_flag = True
            elif key_part.startswith("REACTION") or on_reaction_flag:
                if value_part.strip() != "":
                    reaction_compounds_parts = value_part.split()
                    reactions = reaction_compounds_parts[0]
                    for reaction in reactions.split(","):                    
                        module_reactions.append(reaction)
                    on_reaction_flag = True
            elif key_part.startswith("COMPLETE"):
                on_complete_organism_flag = True

    assert (
        module_identifier is None
    ), """On a well-defined KEGG dump, every entry is ended by '///',
         so we should already have recorded this pathway module to padmet and cleared the parser state."""

    # Save the relations
    # Add all the relations to the padmet object
    logger.info("Saving module to reaction relations")
    for relation in enumerate(list_of_relations):
        if relation.id_in not in padmetRef.dicOfRelationIn:
            padmetRef.dicOfRelationIn[relation.id_in] = []
        padmetRef.dicOfRelationIn[relation.id_in].append(relation)
        if relation.id_out not in padmetRef.dicOfRelationOut:
            padmetRef.dicOfRelationOut[relation.id_out] = []
        padmetRef.dicOfRelationOut[relation.id_out].append(relation)


def from_kegg_to_padmet(
    kegg_dump_root: Path,
    output_file: Optional[str],
    version: str = "NA",
    verbose: bool = False,
):
    """
    Extract KEGG pathway modules database from the KEGG FTP dump. Create a padmet file.

    1. Extract the compounds
    2. Extract the reactions
    3. Extract the KEGG modules as pathways

    Parameters
    ----------
    kegg_dump: Path
        Path to the directory where the FTP dump of KEGG is available
    output_file: Optional[str]
        Path to output, the padmet file. If None provided, no export performed.
    verbose: bool
        if True, print information
    version: KEGG version (usually the date of the call to the KEGG API)

    Returns
    -------
    padmet.PadmetRef
        padmet instance with KEGG pathway modules data from KEGG API.
    """

    if output_file:
        padmet_id = os.path.splitext(os.path.basename(output_file))[0]
    else:
        padmet_id = None
    padmetRef: PadmetSpec = instantiate_padmet(
        "PadmetRef", None, padmet_id, db="KEGG", version=version, verbose=verbose
    )

    # First, read all compound and load them in the PADMet
    parse_kegg_compounds(kegg_dump_root, padmetRef)
    # Then, read all reaction
    parse_kegg_reactions(kegg_dump_root, padmetRef)
    # Finally, read all pathway modules
    parse_kegg_modules(kegg_dump_root, padmetRef)

    # Output the padmet object to file
    if output_file:
        logger.info(f"Generate padmet file {output_file}")
        padmetRef.generateFile(output_file)

    return padmetRef


def main():
    kegg_to_padmet_cli("/tmp/kegg.padmet")


if __name__ == "__main__":
    main()
