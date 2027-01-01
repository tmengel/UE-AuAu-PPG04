#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_2()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:48 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-1.629835,280.3867,9.235734);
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
   
   Double_t Graph0_fx1041[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1041[9] = { 0.3840661, 0.8445132, 1.587718, 2.721367, 3.932004, 5.152053, 6.310941, 7.035397, 7.211583 };
   Double_t Graph0_fex1041[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1041[9] = { 0.0001096502, 0.0002569095, 0.0005498424, 0.001168489, 0.002080505, 0.003275843, 0.00460557, 0.005651964, 0.007169541 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1041,Graph0_fy1041,Graph0_fex1041,Graph0_fey1041);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01041 = new TH1F("Graph_Graph01041","Graph",100,0,247.4);
   Graph_Graph01041->SetMinimum(0);
   Graph_Graph01041->SetMaximum(8.692456);
   Graph_Graph01041->SetDirectory(nullptr);
   Graph_Graph01041->SetStats(0);
   Graph_Graph01041->SetLineWidth(2);
   Graph_Graph01041->SetMarkerStyle(20);
   Graph_Graph01041->SetMarkerSize(1.2);
   Graph_Graph01041->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01041->GetXaxis()->SetNdivisions(505);
   Graph_Graph01041->GetXaxis()->SetLabelFont(42);
   Graph_Graph01041->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01041->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01041->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01041->GetXaxis()->SetTitleFont(42);
   Graph_Graph01041->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01041->GetYaxis()->SetLabelFont(42);
   Graph_Graph01041->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01041->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01041->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01041->GetYaxis()->SetTitleFont(42);
   Graph_Graph01041->GetZaxis()->SetLabelFont(42);
   Graph_Graph01041->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01041->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01041->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01041->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01041);
   
   
   TF1 *f11042 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11042->SetFillColor(19);
   f11042->SetFillStyle(0);
   f11042->SetMarkerStyle(20);
   f11042->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11042->SetLineColor(ci);
   f11042->SetLineStyle(2);
   f11042->SetLineWidth(2);
   f11042->SetChisquare(37084.22);
   f11042->SetNDF(8);
   f11042->GetXaxis()->SetLabelFont(42);
   f11042->GetXaxis()->SetLabelSize(0.05);
   f11042->GetXaxis()->SetTitleSize(0.05);
   f11042->GetXaxis()->SetTitleOffset(1.4);
   f11042->GetXaxis()->SetTitleFont(42);
   f11042->GetYaxis()->SetLabelFont(42);
   f11042->GetYaxis()->SetLabelSize(0.05);
   f11042->GetYaxis()->SetTitleSize(0.05);
   f11042->GetYaxis()->SetTitleOffset(1.4);
   f11042->GetYaxis()->SetTitleFont(42);
   f11042->SetParameter(0,0.3840661);
   f11042->SetParError(0,0);
   f11042->SetParLimits(0,0.3840661,0.3840661);
   f11042->SetParameter(1,0.5702302);
   f11042->SetParError(1,5.256603e-05);
   f11042->SetParLimits(1,0,0);
   f11042->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11042);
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
      tex = new TLatex(0.45,0.31,"20 - 30 % Central");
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
