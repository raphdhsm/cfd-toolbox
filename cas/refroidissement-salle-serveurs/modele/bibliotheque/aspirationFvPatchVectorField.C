/*---------------------------------------------------------------------------*\
    Voir aspirationFvPatchVectorField.H
\*---------------------------------------------------------------------------*/

#include "aspirationFvPatchVectorField.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Constructeurs  * * * * * * * * * * * * * * * //

Foam::aspirationFvPatchVectorField::aspirationFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    directionMixedFvPatchVectorField(p, iF),
    debit_
    (
        Function1<scalar>::New
        (
            "massFlowRate",
            db().time().userUnits(),
            dimMass/dimTime,
            dict
        )
    )
{
    fvPatchVectorField::operator=
    (
        vectorField("value", iF.dimensions(), dict, p.size())
    );

    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = sqr(p.nf());
}


Foam::aspirationFvPatchVectorField::aspirationFvPatchVectorField
(
    const aspirationFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fieldMapper& mapper
)
:
    directionMixedFvPatchVectorField(ptf, p, iF, mapper),
    debit_(ptf.debit_, false)
{}


Foam::aspirationFvPatchVectorField::aspirationFvPatchVectorField
(
    const aspirationFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    directionMixedFvPatchVectorField(ptf, iF),
    debit_(ptf.debit_, false)
{}


// * * * * * * * * * * * * * Fonctions membres  * * * * * * * * * * * * * * //

void Foam::aspirationFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // La masse volumique n'existe pas encore à la lecture du champ
    scalarField rho(patch().size(), 1.18);
    if (db().foundObject<volScalarField>("rho"))
    {
        rho = patch().lookupPatchField<volScalarField, scalar>("rho");
    }

    const vectorField n(patch().nf());
    const scalar Un =
        debit_->value(db().time().value())
       /gSum(scalarField(rho*patch().magSf()));

    refValue() = n*Un;
    refGrad() = Zero;
    valueFraction() = sqr(n);

    directionMixedFvPatchVectorField::updateCoeffs();
    directionMixedFvPatchVectorField::evaluate();
}


void Foam::aspirationFvPatchVectorField::write(Ostream& os) const
{
    fvPatchVectorField::write(os);
    writeEntry
    (
        os,
        db().time().userUnits(),
        dimMass/dimTime,
        debit_()
    );
    writeEntry(os, "value", *this);
}


namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        aspirationFvPatchVectorField
    );
}
