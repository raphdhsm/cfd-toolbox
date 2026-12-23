/*---------------------------------------------------------------------------*\
Classe
    Foam::aspirationFvPatchVectorField

Description
    Aspiration à travers un filtre, une porte grillagée ou la grille d'un
    climatiseur : la perte de charge répartit le débit uniformément, mais n'agit
    pas sur l'air avant qu'il n'entre dans la grille.

    La composante normale de la vitesse est uniforme et donne le débit massique
    demandé ; les composantes tangentielles sont celles de l'air de la salle
    (gradient nul), qui quitte ainsi le domaine avec sa quantité de mouvement.
    Imposer les trois composantes (fixedValue, flowRateInletVelocity) retient au
    contraire la quantité de mouvement tangentielle dans la première maille, où
    elle s'accumule.

Utilisation
    <face>
    {
        type            aspiration;
        massFlowRate    1.32;       // kg/s, constante ou fonction du temps
        value           uniform (0 0 0);
    }
\*---------------------------------------------------------------------------*/

#ifndef aspirationFvPatchVectorField_H
#define aspirationFvPatchVectorField_H

#include "fvPatchFields.H"
#include "directionMixedFvPatchFields.H"
#include "Function1.H"

namespace Foam
{

class aspirationFvPatchVectorField
:
    public directionMixedFvPatchVectorField
{
    autoPtr<Function1<scalar>> debit_;

public:

    TypeName("aspiration");

    aspirationFvPatchVectorField
    (
        const fvPatch&,
        const DimensionedField<vector, volMesh>&,
        const dictionary&
    );

    aspirationFvPatchVectorField
    (
        const aspirationFvPatchVectorField&,
        const fvPatch&,
        const DimensionedField<vector, volMesh>&,
        const fieldMapper&
    );

    aspirationFvPatchVectorField
    (
        const aspirationFvPatchVectorField&
    ) = delete;

    aspirationFvPatchVectorField
    (
        const aspirationFvPatchVectorField&,
        const DimensionedField<vector, volMesh>&
    );

    virtual tmp<fvPatchVectorField> clone
    (
        const DimensionedField<vector, volMesh>& iF
    ) const
    {
        return tmp<fvPatchVectorField>
        (
            new aspirationFvPatchVectorField(*this, iF)
        );
    }

    virtual void updateCoeffs();

    virtual void write(Ostream&) const;
};

}

#endif
