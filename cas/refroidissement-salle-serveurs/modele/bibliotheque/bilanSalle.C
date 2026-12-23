/*---------------------------------------------------------------------------*\
    Voir bilanSalle.H
\*---------------------------------------------------------------------------*/

#include "bilanSalle.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(bilanSalle, 0);
    addToRunTimeSelectionTable(functionObject, bilanSalle, dictionary);
}
}


void Foam::functionObjects::bilanSalle::writeFileHeader(const label i)
{
    writeCommented(file(), "Time");
    writeTabbed(file(), "Tsalle");
    forAll(patches_, j)
    {
        writeTabbed(file(), patches_[j] + ":m");
        writeTabbed(file(), patches_[j] + ":T");
        writeTabbed(file(), patches_[j] + ":Tmax");
        writeTabbed(file(), patches_[j] + ":c");
    }
    file() << endl;
}


Foam::functionObjects::bilanSalle::bilanSalle
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    logFiles(obr_, name),
    patches_(),
    scalaire_()
{
    read(dict);
}


bool Foam::functionObjects::bilanSalle::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);
    patches_ = wordList(dict.lookup("patches"));
    scalaire_ = dict.lookupOrDefault<word>("scalaire", "c");
    resetName(typeName);

    return true;
}


bool Foam::functionObjects::bilanSalle::write()
{
    logFiles::write();

    const volScalarField& T = mesh_.lookupObject<volScalarField>("T");
    const volScalarField& rho = mesh_.lookupObject<volScalarField>("rho");
    const surfaceScalarField& phi =
        mesh_.lookupObject<surfaceScalarField>("phi");
    const bool avecC = mesh_.foundObject<volScalarField>(scalaire_);

    const scalarField m(rho.primitiveField()*mesh_.V());
    const scalar Tsalle = gSum(scalarField(m*T.primitiveField()))/gSum(m);

    if (Pstream::master())
    {
        writeTime(file());
        file() << tab << Tsalle;
    }

    forAll(patches_, j)
    {
        const label id = mesh_.boundary().findIndex(patches_[j]);

        if (id < 0)
        {
            FatalErrorInFunction
                << "patch " << patches_[j] << " introuvable"
                << exit(FatalError);
        }

        const scalarField& Tp = T.boundaryField()[id];
        const scalarField& phip = phi.boundaryField()[id];
        const scalarField& Sp = mesh_.magSf().boundaryField()[id];

        // Poids : débit, ou aire si la face est à l'arrêt
        const scalar mp = gSum(phip);
        scalarField w(Sp);
        if (mag(mp) > 1e-6)
        {
            w = mag(phip);
        }
        const scalar sw = gSum(w);
        const scalar Tm = gSum(scalarField(w*Tp))/sw;
        const scalar Tx = gMax(Tp);
        const scalar cm =
            avecC
          ? gSum
            (
                scalarField
                (
                    w
                   *mesh_.lookupObject<volScalarField>(scalaire_)
                       .boundaryField()[id]
                )
            )/sw
          : 0;

        if (Pstream::master())
        {
            file() << tab << mp << tab << Tm << tab << Tx << tab << cm;
        }
    }

    if (Pstream::master())
    {
        file() << endl;
    }

    return true;
}
