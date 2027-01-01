#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:35 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-0.9901629,280.3867,5.610923);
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
   
   Double_t Graph0_fx1081[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1081[9] = { 0.2572334, 0.5586144, 1.034312, 1.737838, 2.466238, 3.182584, 3.848873, 4.261714, 4.383234 };
   Double_t Graph0_fex1081[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1081[9] = { 9.201107e-05, 0.0002128156, 0.0004364941, 0.0008615942, 0.001442913, 0.002175784, 0.002978278, 0.003604221, 0.004497017 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1081,Graph0_fy1081,Graph0_fex1081,Graph0_fey1081);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01081 = new TH1F("Graph_Graph01081","Graph",100,0,247.4);
   Graph_Graph01081->SetMinimum(0);
   Graph_Graph01081->SetMaximum(5.280868);
   Graph_Graph01081->SetDirectory(nullptr);
   Graph_Graph01081->SetStats(0);
   Graph_Graph01081->SetLineWidth(2);
   Graph_Graph01081->SetMarkerStyle(20);
   Graph_Graph01081->SetMarkerSize(1.2);
   Graph_Graph01081->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01081->GetXaxis()->SetNdivisions(505);
   Graph_Graph01081->GetXaxis()->SetLabelFont(42);
   Graph_Graph01081->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01081->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01081->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01081->GetXaxis()->SetTitleFont(42);
   Graph_Graph01081->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01081->GetYaxis()->SetLabelFont(42);
   Graph_Graph01081->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01081->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01081->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01081->GetYaxis()->SetTitleFont(42);
   Graph_Graph01081->GetZaxis()->SetLabelFont(42);
   Graph_Graph01081->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01081->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01081->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01081->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01081);
   
   
   TF1 *f11082 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11082->SetFillColor(19);
   f11082->SetFillStyle(0);
   f11082->SetMarkerStyle(20);
   f11082->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11082->SetLineColor(ci);
   f11082->SetLineStyle(2);
   f11082->SetLineWidth(2);
   f11082->SetChisquare(40187.64);
   f11082->SetNDF(8);
   f11082->GetXaxis()->SetLabelFont(42);
   f11082->GetXaxis()->SetLabelSize(0.05);
   f11082->GetXaxis()->SetTitleSize(0.05);
   f11082->GetXaxis()->SetTitleOffset(1.4);
   f11082->GetXaxis()->SetTitleFont(42);
   f11082->GetYaxis()->SetLabelFont(42);
   f11082->GetYaxis()->SetLabelSize(0.05);
   f11082->GetYaxis()->SetTitleSize(0.05);
   f11082->GetYaxis()->SetTitleOffset(1.4);
   f11082->GetYaxis()->SetTitleFont(42);
   f11082->SetParameter(0,0.2572334);
   f11082->SetParError(0,0);
   f11082->SetParLimits(0,0.2572334,0.2572334);
   f11082->SetParameter(1,0.5534216);
   f11082->SetParError(1,5.80989e-05);
   f11082->SetParLimits(1,0,0);
   f11082->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11082);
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
      tex = new TLatex(0.45,0.31,"40 - 50 % Central");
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
   TLegendEntry *entry=leg->AddEntry("f1","k = 0.55 #pm 0.00","l");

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
