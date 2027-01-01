#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_0()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:48 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-2.226071,280.3867,12.6144);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t Graph0_fx1001[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1001[9] = { 0.5495561, 1.208865, 2.265305, 3.850173, 5.500392, 7.123528, 8.642345, 9.57941, 9.852381 };
   Double_t Graph0_fex1001[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1001[9] = { 0.0001250036, 0.0002905693, 0.0006262782, 0.001366257, 0.002494746, 0.004010323, 0.005735638, 0.007159087, 0.00945181 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1001,Graph0_fy1001,Graph0_fex1001,Graph0_fey1001);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01001 = new TH1F("Graph_Graph01001","Graph",100,0,247.4);
   Graph_Graph01001->SetMinimum(0);
   Graph_Graph01001->SetMaximum(11.87238);
   Graph_Graph01001->SetDirectory(nullptr);
   Graph_Graph01001->SetStats(0);
   Graph_Graph01001->SetLineWidth(2);
   Graph_Graph01001->SetMarkerStyle(20);
   Graph_Graph01001->SetMarkerSize(1.2);
   Graph_Graph01001->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01001->GetXaxis()->SetNdivisions(505);
   Graph_Graph01001->GetXaxis()->SetLabelFont(42);
   Graph_Graph01001->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01001->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01001->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01001->GetXaxis()->SetTitleFont(42);
   Graph_Graph01001->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01001->GetYaxis()->SetLabelFont(42);
   Graph_Graph01001->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01001->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01001->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01001->GetYaxis()->SetTitleFont(42);
   Graph_Graph01001->GetZaxis()->SetLabelFont(42);
   Graph_Graph01001->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01001->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01001->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01001->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01001);
   
   
   TF1 *f11002 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11002->SetFillColor(19);
   f11002->SetFillStyle(0);
   f11002->SetMarkerStyle(20);
   f11002->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11002->SetLineColor(ci);
   f11002->SetLineStyle(2);
   f11002->SetLineWidth(2);
   f11002->SetChisquare(54546.57);
   f11002->SetNDF(8);
   f11002->GetXaxis()->SetLabelFont(42);
   f11002->GetXaxis()->SetLabelSize(0.05);
   f11002->GetXaxis()->SetTitleSize(0.05);
   f11002->GetXaxis()->SetTitleOffset(1.4);
   f11002->GetXaxis()->SetTitleFont(42);
   f11002->GetYaxis()->SetLabelFont(42);
   f11002->GetYaxis()->SetLabelSize(0.05);
   f11002->GetYaxis()->SetTitleSize(0.05);
   f11002->GetYaxis()->SetTitleOffset(1.4);
   f11002->GetYaxis()->SetTitleFont(42);
   f11002->SetParameter(0,0.5495561);
   f11002->SetParError(0,0);
   f11002->SetParLimits(0,0.5495561,0.5495561);
   f11002->SetParameter(1,0.565463);
   f11002->SetParError(1,4.514014e-05);
   f11002->SetParLimits(1,0,0);
   f11002->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11002);
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.45,0.45,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.38,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.31,"0 - 10 % Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   
   TLegend *leg = new TLegend(0.18,0.8,0.35,0.9,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("f1","k = 0.57 #pm 0.00","l");

   ci = TColor::GetColor("#ff0000");
   entry->SetLineColor(ci);
   entry->SetLineStyle(2);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   leg->Draw();
   c->Modified();
   c->SetSelected(c);
}
