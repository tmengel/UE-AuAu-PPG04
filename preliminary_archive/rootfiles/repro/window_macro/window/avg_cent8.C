#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-20.64992,227.8704,117.0162);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent8_fx1049[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent8_fy1049[8] = { 0.5159048, 2.039796, 6.080885, 15.12114, 28.1201, 45.08117, 66.11761, 84.71763 };
   Double_t g_avg_et_cent8_fex1049[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent8_fey1049[8] = { 0.0003943773, 0.001571323, 0.004717479, 0.01183251, 0.02222621, 0.03601047, 0.05314399, 0.06873505 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent8_fx1049,g_avg_et_cent8_fy1049,g_avg_et_cent8_fex1049,g_avg_et_cent8_fey1049);
   gre->SetName("g_avg_et_cent8");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent81049 = new TH1F("Graph_g_avg_et_cent81049","Graph",100,0,185.8);
   Graph_g_avg_et_cent81049->SetMinimum(0);
   Graph_g_avg_et_cent81049->SetMaximum(110.1329);
   Graph_g_avg_et_cent81049->SetDirectory(nullptr);
   Graph_g_avg_et_cent81049->SetStats(0);
   Graph_g_avg_et_cent81049->SetLineWidth(2);
   Graph_g_avg_et_cent81049->SetMarkerStyle(20);
   Graph_g_avg_et_cent81049->SetMarkerSize(1.2);
   Graph_g_avg_et_cent81049->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent81049->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent81049->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent81049->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent81049->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent81049->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent81049->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent81049->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent81049->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent81049->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent81049->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent81049->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent81049->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent81049->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent81049->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent81049->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent81049->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent81049->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent81049->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent81049->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent81049);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"16-18%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
