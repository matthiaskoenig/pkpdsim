# sbml

The SBML writing kit, the layer below the libraries of pkpdsim: the units of a model, the numbers with their provenance, the parameters and the observers these numbers become, the initial assignment of a constant with the taxon of a build, and the container which collects the objects of a part of a model. The PBPK library, the zonation engine and the machine perfusion library write SBML with these pieces, so they share them without importing each other; the numbers themselves are the [parameter database](../database.md).

Every name of the kit is imported from the kit: the modules of the libraries do not re-export it.

::: pkpdsim.sbml
    options:
      members: false

## units

::: pkpdsim.sbml.units

## values

::: pkpdsim.sbml.values

## parameters

::: pkpdsim.sbml.parameters

## objects

::: pkpdsim.sbml.objects

## annotation

::: pkpdsim.sbml.annotation

## domains

The writer of the domain contract, see [Domains](../pbpk/domains.md). The reader is the one of sbmlsim, which this module re-exports, so `Domain`, `Values`, `domain_of` and `domains` are documented in [domains](https://matthiaskoenig.github.io/sbmlsim/api/domains/) of sbmlsim and imported from here unchanged.

::: pkpdsim.sbml.domains
