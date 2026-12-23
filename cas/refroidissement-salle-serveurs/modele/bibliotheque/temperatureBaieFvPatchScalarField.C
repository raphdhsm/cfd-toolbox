/*---------------------------------------------------------------------------*\
    Voir temperatureBaieFvPatchScalarField.H
\*---------------------------------------------------------------------------*/

#include "temperatureBaieFvPatchScalarField.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * Fonctions privées  * * * * * * * * * * * * * * //

Foam::scalarField Foam::temperatureBaieFvPatchScalarField::altitudes
(
    const fvPatch& p
) const
{
    List<scalarList> parts(Pstream::nProcs());
    parts[Pstream::myProcNo()] = scalarList(p.Cf().component(vector::Z)());
    Pstream::gatherList(parts);
    Pstream::scatterList(parts);

    DynamicList<scalar> z;
    forAll(parts, i)
    {
        z.append(parts[i]);
    }
    sort(z);

    DynamicList<scalar> u;
    forAll(z, i)
    {
        if (!u.size() || z[i] - u.last() > 1e-4)
        {
            u.append(z[i]);
        }
    }

    return scalarField(u);
}


Foam::labelList Foam::temperatureBaieFvPatchScalarField::numeros
(
    const fvPatch& p
) const
{
    const scalarField z(p.Cf().component(vector::Z));
    labelList n(z.size(), 0);

    forAll(z, i)
    {
        scalar d = great;
        forAll(rangees_, k)
        {
            if (mag(z[i] - rangees_[k]) < d)
            {
                d = mag(z[i] - rangees_[k]);
                n[i] = k;
            }
        }
    }

    return n;
}


void Foam::temperatureBaieFvPatchScalarField::construireRangees()
{
    const fvBoundaryMesh& bm = patch().boundaryMesh();
    const label id = bm.findIndex(avant_);

    if (id < 0)
    {
        FatalErrorInFunction
            << "patch " << avant_ << " introuvable (condition du patch "
            << patch().name() << ")" << exit(FatalError);
    }

    rangees_ =
        parHauteur_ ? altitudes(bm[id]) : scalarField(1, scalar(0));
    rangeeAvant_ = numeros(bm[id]);
    rangeeArriere_ = numeros(patch());
}


// * * * * * * * * * * * * * * Constructeurs  * * * * * * * * * * * * * * * //

Foam::temperatureBaieFvPatchScalarField::temperatureBaieFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict),
    avant_(dict.lookup("avant")),
    puissance_
    (
        Function1<scalar>::New
        (
            "puissance",
            db().time().userUnits(),
            dimPower,
            dict
        )
    ),
    parHauteur_(word(dict.lookupOrDefault<word>("mode", "parHauteur")) == "parHauteur"),
    Cp_(dict.lookupOrDefault<scalar>("Cp", 1004.4)),
    capacite_(dict.lookupOrDefault<scalar>("capacite", 0)),
    efficacite_(dict.lookupOrDefault<scalar>("efficacite", 0.5)),
    Ts_(),
    Ts0_(),
    indiceTemps_(-1),
    rangees_(),
    rangeeAvant_(),
    rangeeArriere_()
{
    if (dict.found("Ts"))
    {
        // Liste toujours en texte, même dans un fichier de champ binaire
        ITstream is(dict.lookup("Ts"));
        is.format(IOstream::ASCII);
        Ts_ = scalarField(scalarList(is));
        Ts0_ = Ts_;
    }
}


Foam::temperatureBaieFvPatchScalarField::temperatureBaieFvPatchScalarField
(
    const temperatureBaieFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    avant_(ptf.avant_),
    puissance_(ptf.puissance_, false),
    parHauteur_(ptf.parHauteur_),
    Cp_(ptf.Cp_),
    capacite_(ptf.capacite_),
    efficacite_(ptf.efficacite_),
    Ts_(ptf.Ts_),
    Ts0_(ptf.Ts0_),
    indiceTemps_(-1),
    rangees_(),
    rangeeAvant_(),
    rangeeArriere_()
{}


Foam::temperatureBaieFvPatchScalarField::temperatureBaieFvPatchScalarField
(
    const temperatureBaieFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    avant_(ptf.avant_),
    puissance_(ptf.puissance_, false),
    parHauteur_(ptf.parHauteur_),
    Cp_(ptf.Cp_),
    capacite_(ptf.capacite_),
    efficacite_(ptf.efficacite_),
    Ts_(ptf.Ts_),
    Ts0_(ptf.Ts0_),
    indiceTemps_(ptf.indiceTemps_),
    rangees_(ptf.rangees_),
    rangeeAvant_(ptf.rangeeAvant_),
    rangeeArriere_(ptf.rangeeArriere_)
{}


// * * * * * * * * * * * * * Fonctions membres  * * * * * * * * * * * * * * //

void Foam::temperatureBaieFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (!rangees_.size())
    {
        construireRangees();
    }

    const label n = rangees_.size();
    const fvPatch& av = patch().boundaryMesh()[patch().boundaryMesh().findIndex(avant_)];

    const volScalarField& T =
        static_cast<const volScalarField&>(internalField());
    const scalarField& Tav = T.boundaryField()[av.index()];
    const scalarField& Sav = av.magSf();

    // Débit sortant du domaine par la face avant (absent avant le 1er pas)
    scalarField phi(Tav.size(), 0);
    if (db().foundObject<surfaceScalarField>("phi"))
    {
        phi = max
        (
            db().lookupObject<surfaceScalarField>("phi")
               .boundaryField()[av.index()],
            scalar(0)
        );
    }

    // Moyennes par rangée, pondérées par le débit (par l'aire s'il est nul)
    scalarField m(n, 0), mT(n, 0), S(n, 0), ST(n, 0);
    forAll(Tav, i)
    {
        const label k = rangeeAvant_[i];
        m[k] += phi[i];
        mT[k] += phi[i]*Tav[i];
        S[k] += Sav[i];
        ST[k] += Sav[i]*Tav[i];
    }
    reduce(m, sumOp<scalarField>());
    reduce(mT, sumOp<scalarField>());
    reduce(S, sumOp<scalarField>());
    reduce(ST, sumOp<scalarField>());

    const scalar mTot = sum(m);
    const scalar P = puissance_->value(db().time().value());
    scalarField Tarr(n);

    if (indiceTemps_ != db().time().timeIndex())
    {
        indiceTemps_ = db().time().timeIndex();
        Ts0_ = Ts_;
    }

    forAll(Tarr, k)
    {
        const scalar Tf = m[k] > 1e-9 ? mT[k]/m[k] : ST[k]/S[k];
        const scalar dT = mTot > 1e-6 ? P/(mTot*Cp_) : 0;

        if (capacite_ > 0)
        {
            if (Ts_.size() != n)
            {
                // Départ : régime permanent de la baie
                Ts_.setSize(n);
                Ts0_.setSize(n);
                forAll(Ts_, j)
                {
                    const scalar Tj = m[j] > 1e-9 ? mT[j]/m[j] : ST[j]/S[j];
                    Ts_[j] = Tj + dT/efficacite_;
                }
                Ts0_ = Ts_;
            }

            // Part de la rangée dans la baie : inertie et puissance
            // réparties comme l'aire de la face avant
            const scalar f = S[k]/sum(S);
            const scalar G = efficacite_*m[k]*Cp_;
            const scalar r = db().time().deltaTValue()/(f*capacite_);
            Ts_[k] = (Ts0_[k] + r*(f*P + G*Tf))/(1 + r*G);
            Tarr[k] = Tf + efficacite_*(Ts_[k] - Tf);
        }
        else
        {
            Tarr[k] = Tf + dT;
        }
    }

    scalarField Tw(patch().size());
    forAll(Tw, i)
    {
        Tw[i] = Tarr[rangeeArriere_[i]];
    }

    operator==(Tw);
    fixedValueFvPatchScalarField::updateCoeffs();
}


void Foam::temperatureBaieFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    writeEntry(os, "avant", avant_);
    writeEntry(os, db().time().userUnits(), dimPower, puissance_());
    writeEntry(os, "mode", word(parHauteur_ ? "parHauteur" : "uniforme"));
    writeEntry(os, "Cp", Cp_);
    writeEntry(os, "capacite", capacite_);
    writeEntry(os, "efficacite", efficacite_);
    if (Ts_.size())
    {
        writeKeyword(os, "Ts") << Ts_.size() << token::BEGIN_LIST;
        forAll(Ts_, k)
        {
            os  << (k ? " " : "") << Ts_[k];
        }
        os  << token::END_LIST << token::END_STATEMENT << nl;
    }
    writeEntry(os, "value", *this);
}


namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        temperatureBaieFvPatchScalarField
    );
}
